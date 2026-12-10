function R = run_Step15j_Pooled_Transient_Event_Feedback_CV_C(cvDir, folds, outDir, options)
% Five-fold paired evaluation on the existing Step14j event-group partition.
% A group contains all chains of windows sharing waveform samples.
% Patients and recordings can occur in both train and test. The scored unit
% is a labeled window in a held-out event group.
%
% [] folds previews the saved plan. 1 runs one fold. 1:5 runs or resumes all.
% options are the CV-aware Step15b head settings. Event defaults mine missed
% positives (base pTrain < .60) and hard reference negatives (pTrain >= .75)
% at saved outer-training window centers. Set eventIncludeNegatives=false
% for positive-only feedback. Use a separate outDir for a changed protocol.
% All fitting, replay and scoring use the saved epoch tensors. Deep Learning
% Toolbox is required. FIFs, FieldTrip and full-recording scans are not used.

root = '/data/MEG/Research/SpikeDetection/DL_model';
if nargin < 1 || isempty(cvDir), cvDir = fullfile(root,'cv_Pooled_Transient_Event_4Train_1Test'); end
if nargin < 2, folds = []; end
if nargin < 3 || isempty(outDir)
    outDir = fullfile(fileparts(char(cvDir)),'cv_Pooled_Transient_Event_Feedback_4Train_1Test');
end
if nargin < 4 || isempty(options), options = struct(); end
assert(isstruct(options) && isscalar(options) && ~any(isfield(options,{'cvPlanFile','scoreOuterTest'})), ...
    'Supply a head settings struct. The runner controls cvPlanFile and scoreOuterTest.');
assert(isnumeric(folds) && all(ismember(folds(:),1:5)) && numel(unique(folds))==numel(folds), ...
    'Select distinct event-group folds from 1 to 5.');
cvDir = canonical_directory(cvDir);
planFile = fullfile(cvDir,'analysis_plan.mat');
assert(isfile(planFile), ...
    'Missing Step14j event-CV plan. Run the base event CV first: %s',planFile);
S = load(planFile,'spec');
assert(isfield(S,'spec') && strcmp(S.spec.Version,'pooled_eventgroup_4train_1test_v1'), ...
    'Choose the baseline event-group CV directory.');
L = S.spec.Ledger;
required = {'EventUID','EventGroup','Subject','Fold','SourceSplit','SourceRow','Label'};
assert(istable(L) && all(ismember(required,L.Properties.VariableNames)) && ...
    isequal(sort(unique(L.Fold(:))),(1:5)') && ...
    all(isfinite(L.EventGroup) & L.EventGroup>=1 & L.EventGroup==fix(L.EventGroup)), ...
    'The saved Step14j ledger lacks valid event groups or folds.');
assignments = unique([L.EventGroup,L.Fold],'rows');
assert(size(assignments,1)==numel(unique(L.EventGroup)), ...
    'One or more overlap groups occur in multiple outer folds.');

baseModel = strings(5,1);
baseAvailable = false(5,1);
trainGroups = zeros(5,1);
testGroups = zeros(5,1);
testWindows = zeros(5,1);
sharedPatients = zeros(5,1);
for f = 1:5
    baseModel(f) = string(fullfile(cvDir,sprintf('fold_%02d',f),'model.mat'));
    baseAvailable(f) = isfile(baseModel(f));
    test = L.Fold==f;
    trainGroups(f) = numel(unique(L.EventGroup(~test)));
    testGroups(f) = numel(unique(L.EventGroup(test)));
    testWindows(f) = nnz(test);
    sharedPatients(f) = numel(intersect(L.Subject(~test),L.Subject(test)));
end
foldPlan = table((1:5)',baseModel,baseAvailable,trainGroups,testGroups,testWindows,sharedPatients, ...
    'VariableNames',{'Fold','BaseModel','BaseAvailable','TrainEventGroups','TestEventGroups', ...
    'TestWindows','SharedTrainTestPatients'});
R = struct('SplitUnit',"event_group",'PlanFile',planFile,'OutDir',char(outDir), ...
    'FoldPlan',foldPlan,'FoldResults',table(),'OutOfFoldWindows',table(), ...
    'WindowMetrics',table(),'WindowComparison',table(),'MeanFoldMetrics',table());
disp(foldPlan)
if isempty(folds), return; end
assert(all(baseAvailable(folds)), ...
    'Complete Step14j base model.mat for the selected event-group folds first.');

here = fileparts(mfilename('fullpath'));
assert(strcmp(which('Step15b_FineTune_SpikeScout_Head_C'), ...
    fullfile(here,'Step15b_FineTune_SpikeScout_Head_C.m')), ...
    'Run from the extracted Feedback_Event_CV folder to use its event-aware Step15b.');
assert(exist('Step14j_Group_Transient_Events','file')==2, ...
    'Add the Step14j event grouping file included in the bundle.');
if ~isfolder(outDir), mkdir(outDir); end
outDir = canonical_directory(outDir);
assert(~strcmp(outDir,cvDir),'Choose a separate output folder for the adapted models.');
R.OutDir = outDir;
lockFolder = fullfile(outDir,'.event_feedback_cv_in_progress');
lock = javaObject('java.io.File',lockFolder);
assert(lock.mkdir(),'Another event-feedback CV run is writing here, or a prior lock remains: %s',lockFolder);
releaseLock = onCleanup(@()rmdir(lockFolder)); %#ok<NASGU>

planStamp = file_stamp(planFile);
protocol = struct('Version','event_group_window_feedback_cv_v1', ...
    'PlanFile',planFile,'PlanStamp',planStamp,'HeadOptions',options, ...
    'HeadSource',fileread(which('Step15b_FineTune_SpikeScout_Head_C')), ...
    'GroupingSource',fileread(which('Step14j_Group_Transient_Events')));
foldModels = strings(5,1);
for f = 1:5
    foldModels(f) = string(fullfile(outDir,sprintf('fold_%02d',f),'adapted_model.mat'));
end
protocolFile = fullfile(outDir,'event_feedback_protocol.mat');
if any(isfile(foldModels))
    assert(isfile(protocolFile),'Adapted models exist without a saved event-feedback protocol.');
    prior = load(protocolFile,'protocol');
    assert(isequaln(prior.protocol,protocol), ...
        'The existing folder uses a different event-feedback protocol. Choose a new outDir.');
else
    save(protocolFile,'protocol','-v7.3');
end
headOptions = options;
headOptions.cvPlanFile = planFile;
headOptions.scoreOuterTest = true;

for f = reshape(folds,1,[])
    if isfile(foldModels(f))
        fprintf('\nEvent feedback fold %d/5 already completed.\n',f);
        continue
    end
    fprintf('\nEvent feedback fold %d/5. Mining labeled outer-training windows.\n',f);
    Step15b_FineTune_SpikeScout_Head_C(baseModel(f),[],foldModels(f),headOptions);
end

for f = 1:5
    if ~isfile(foldModels(f)), continue; end
    data = load(foldModels(f),'feedbackAdaptationInfo','feedbackWindowDiagnostics', ...
        'OuterWindowScores','OuterWindowSummary');
    info = data.feedbackAdaptationInfo;
    assert(strcmp(info.CV.PlanFile,planFile) && isequal(info.CV.PlanStamp,planStamp) && ...
        info.CV.Fold==f && strcmp(info.BaseModelFile,baseModel(f)) && ...
        isequal(info.BaseModelStamp,file_stamp(baseModel(f))), ...
        'Adapted checkpoint provenance no longer matches event fold %d.',f);
    expected = L(L.Fold==f,{'EventUID','EventGroup'});
    scores = data.OuterWindowScores;
    assert(isequal(scores.EventUID,expected.EventUID) && ...
        isequal(scores.EventGroup,expected.EventGroup) && all(scores.Fold==f), ...
        'Held-out window scores no longer match event fold %d.',f);
    W = data.OuterWindowSummary;
    W.Fold = repmat(f,height(W),1);
    W.TestEventGroups = repmat(testGroups(f),height(W),1);
    W.SharedTrainTestPatients = repmat(sharedPatients(f),height(W),1);
    labels = data.feedbackWindowDiagnostics.Label;
    runs = table(f,baseModel(f),foldModels(f),nnz(labels==1),nnz(labels==0), ...
        'VariableNames',{'Fold','BaseModel','AdaptedModel','PositiveFeedback','ReferenceNegativeFeedback'});
    R.FoldResults = [R.FoldResults; runs];
    R.OutOfFoldWindows = [R.OutOfFoldWindows; scores];
    R.WindowMetrics = [R.WindowMetrics; W];
end
R.WindowComparison = compare_window_metrics(R.WindowMetrics);
W = R.WindowComparison;
R.MeanFoldMetrics = table(height(W),sum(W.TestWindows), ...
    mean(W.BaseAP),mean(W.AdaptedAP),mean(W.DeltaAP), ...
    mean(W.BaseAUROC),mean(W.AdaptedAUROC),mean(W.DeltaAUROC), ...
    'VariableNames',{'FoldsScored','TestWindows','BaseMeanAP','AdaptedMeanAP','MeanDeltaAP', ...
    'BaseMeanAUROC','AdaptedMeanAUROC','MeanDeltaAUROC'});
save(fullfile(outDir,'event_feedback_cv_results.mat'),'R','-v7.3');
writetable(R.FoldResults,fullfile(outDir,'event_feedback_fold_results.csv'));
writetable(R.OutOfFoldWindows,fullfile(outDir,'heldout_event_window_scores.csv'));
writetable(R.WindowComparison,fullfile(outDir,'heldout_event_window_comparison.csv'));
writetable(R.MeanFoldMetrics,fullfile(outDir,'heldout_event_mean_fold_metrics.csv'));
disp(R.FoldResults)
disp(R.WindowComparison)
disp(R.MeanFoldMetrics)
end

function T = compare_window_metrics(W)
base = W(string(W.Model)=="Base",:);
adapted = W(string(W.Model)=="Adapted",:);
assert(isequal(base.Fold,adapted.Fold) && isequal(base.Windows,adapted.Windows), ...
    'The base and adapted evaluations must cover the same folds and windows.');
T = table(base.Fold,base.TestEventGroups,base.Windows,base.SharedTrainTestPatients, ...
    base.AP,adapted.AP,adapted.AP-base.AP,base.AUROC,adapted.AUROC,adapted.AUROC-base.AUROC, ...
    'VariableNames',{'Fold','TestEventGroups','TestWindows','SharedTrainTestPatients', ...
    'BaseAP','AdaptedAP','DeltaAP','BaseAUROC','AdaptedAUROC','DeltaAUROC'});
end

function path = canonical_directory(path)
[status,d] = fileattrib(char(path));
assert(status && isscalar(d) && d.directory,'Missing folder: %s',char(path));
file = javaObject('java.io.File',d.Name);
path = char(file.getCanonicalPath());
end

function stamp = file_stamp(path)
d = dir(char(path));
assert(isscalar(d) && ~d.isdir,'Expected one file: %s',char(path));
stamp = [d.bytes d.datenum];
end
