function R = Step15b_FineTune_SpikeScout_Head_C(baseModelFile, feedbackFile, outModelFile, options)
% Adapt ONLY the two-class FC head, keeping inference-mode GAP features fixed.
% Feedback: Step15a X (N x 306 x 151 single), Rows and base-model metadata.
% Replay: a deterministic, balanced subset of the original X_train only.
% Original train/val/test patients ALL count as exposed by the all-111 base.
% Feedback test patients must be absent from that entire original cohort.
% New feedback-test windows are diagnostics, not continuous detection rates.
% Required: Deep Learning Toolbox, Statistics toolbox is NOT required.
% options: datasetFileOverride, miniBatchSize, replayPerClass, rngSeed,
% anchorLambda, feedbackFraction (default 0.5 within each class), maxIterations, gradientTolerance,
% decisionThreshold, evaluateFeedbackTest, featureLayer, headLayer.
% CV copy: optional cvPlanFile selects a TRUE patient-CV fold checkpoint and
% restricts replay/feedback to its outer training patients. scoreOuterTest
% (default true in CV mode) saves paired original outer-test window scores.
% Event mode: leave feedbackFile empty and supply an event-group cvPlanFile.
% Only original outer-training ledger windows are mined from saved pTrain:
% Label=1 with p<eventPositiveCutoff (0.60), and optionally reference Label=0
% with p>=eventNegativeCutoff (0.75), controlled by eventIncludeNegatives=true.
% Event mode never reads continuous FIFs or adds new event windows/marks.
if nargin < 4 || isempty(options), options = struct(); end
o = defaults(options);
baseModelFile = char(baseModelFile); feedbackFile = char(feedbackFile);
eventRequested=isempty(feedbackFile);
assert(isfile(baseModelFile) && (isfile(feedbackFile) || (eventRequested&&~isempty(o.cvPlanFile))), ...
    'FeedbackHead:Files', 'Supply a base model and feedback MAT, or empty feedback with an event-CV plan.');
if nargin < 3 || isempty(outModelFile)
    [folder, name] = fileparts(baseModelFile);
    outModelFile = fullfile(folder, [name '_HeadFeedback_' datestr(now,'yyyymmdd_HHMMSS') '.mat']);
end
outModelFile = char(outModelFile);
assert(~isfile(outModelFile)&&~isfolder(outModelFile), 'FeedbackHead:Exists', 'Output already exists: %s', outModelFile);
assert(~strcmp(path_key(baseModelFile), path_key(outModelFile)) && ...
    ~strcmp(path_key(feedbackFile), path_key(outModelFile)), ...
    'FeedbackHead:Output', 'Save to a separate new model file.');

M = load(baseModelFile);
assert(~isfield(M,'feedbackAdaptationInfo'), 'FeedbackHead:OriginalBase', ...
    'This first-pass workflow requires the original base model, not an already adapted feedback model.');
assert(isfield(M,'bestEpoch') && isnumeric(M.bestEpoch) && isreal(M.bestEpoch) && ...
    isscalar(M.bestEpoch) && isfinite(M.bestEpoch) && M.bestEpoch >= 1 && ...
    M.bestEpoch == floor(M.bestEpoch), 'FeedbackHead:BaseEpoch', ...
    'The original base model must contain its real positive integer bestEpoch.');
baseModelEpoch = M.bestEpoch;
assert(isfield(M,'normalizationC') && isfield(M,'spikeScoutMeta') && ...
    strcmp(M.normalizationC.version,'run_type_robust_v1'), ...
    'FeedbackHead:Metadata', 'Expected a Normalization C SpikeScout bundle.');
meta = M.spikeScoutMeta;
assert(all(isfield(meta, {'sourceDatasetFile','preprocessSpec','chanLabels', ...
    'windowSec','classOrder','FsModel','Cmodel','Tmodel'})) && ...
    isequal([meta.FsModel meta.Cmodel meta.Tmodel],[200 306 151]) && ...
    isequal(double(meta.classOrder(:).'),[0 1]) && ...
    isequal(double(meta.windowSec(:).'),[-0.25 0.5]), ...
    'FeedbackHead:Metadata', 'Unexpected input dimensions, class order or epoch window.');
if ~eventRequested
    F = load(feedbackFile,'Rows','baseModelFile','baseModelStamp','spikeScoutMeta');
    assert(all(isfield(F,{'Rows','baseModelFile','spikeScoutMeta'})) && ...
        istable(F.Rows) && isequaln(F.spikeScoutMeta,meta), ...
        'FeedbackHead:Feedback', 'Feedback must use exactly this base model metadata.');
    assert_same_base(baseModelFile,F);
    rows = F.Rows;
    required = {'PatientID','Label','Split','Eligible','Source'};
    assert(all(ismember(required,rows.Properties.VariableNames)), ...
        'FeedbackHead:Rows', 'Feedback Rows is missing required columns.');
    patient = patient_key(rows.PatientID);
    role = lower(strtrim(string(rows.Split(:))));
    y = double(rows.Label(:)); eligible = double(rows.Eligible(:));
    assert(all(~ismissing(patient) & strlength(patient)>0) && ...
        all(ismember(role,["train","test"])) && all(ismember(y,[0 1])) && ...
        all(ismember(eligible,[0 1])), 'FeedbackHead:Rows', ...
        'Patient IDs, train/test roles, binary labels or eligibility flags are invalid.');
    eligible = logical(eligible);
    trainRows = find(eligible & role=="train");
    testRows = find(eligible & role=="test");
    assert(~isempty(trainRows), 'FeedbackHead:TrainingRows', 'No eligible feedback training windows.');
    trainPatients = unique(patient(role=="train"));
    testPatients = unique(patient(role=="test"));
    assert(isempty(intersect(trainPatients,testPatients)), 'FeedbackHead:PatientLeakage', ...
        'A feedback patient cannot occur in both train and test.');
    feedback = matfile(feedbackFile);
    assert(isequal(size(feedback,'X'),[height(rows) 306 151]), ...
        'FeedbackHead:Waveforms', 'Feedback X must align with Rows and have 306 x 151 samples per window.');
    info = whos('-file',feedbackFile,'X');
    assert(isscalar(info) && strcmp(info.class,'single'), ...
        'FeedbackHead:Waveforms', 'Feedback X must contain single-precision normalized epochs.');
else
    rows=table(); patient=strings(0,1); role=strings(0,1); y=zeros(0,1);
    trainRows=zeros(0,1); testRows=zeros(0,1);
    trainPatients=strings(0,1); testPatients=strings(0,1); feedback=[];
end

datasetFile = char(meta.sourceDatasetFile);
if ~isempty(o.datasetFileOverride)
    [~, a, ax] = fileparts(datasetFile); [~, b, bx] = fileparts(o.datasetFileOverride);
    assert(strcmp([a ax],[b bx]), 'FeedbackHead:Dataset', ...
        'A relocated original dataset must preserve its exact basename.');
    datasetFile = char(o.datasetFileOverride);
end
assert(isfile(datasetFile), 'FeedbackHead:Dataset', ...
    'Original dataset unavailable. Set options.datasetFileOverride: %s', datasetFile);
fields = {'y_train','y_val','y_test','subject_id_train','subject_id_val', ...
    'subject_id_test','normalizationC','preprocessSpec','chanLabels'};
if ~isempty(o.cvPlanFile)
    fields=[fields {'event_uid_train','event_uid_val','event_uid_test'}];
end
D = load(datasetFile,fields{:});
assert(all(isfield(D,fields)) && strcmp(D.normalizationC.version,M.normalizationC.version) && ...
    isequaln(D.preprocessSpec,meta.preprocessSpec) && ...
    isequal(channel_key(D.chanLabels),channel_key(meta.chanLabels)), ...
    'FeedbackHead:Dataset', 'Original dataset preprocessing or channel order does not match the bundle.');
source = matfile(datasetFile);
basePatients = strings(0,1);
for split = ["train","val","test"]
    labels = double(D.(['y_' char(split)])(:));
    ids = patient_key(D.(['subject_id_' char(split)]));
    assert(numel(ids)==numel(labels) && all(ismember(labels,[0 1])) && ...
        all(~ismissing(ids) & strlength(ids)>0) && ...
        isequal(size(source,['X_' char(split)]),[numel(labels) 306 151]), ...
        'FeedbackHead:Dataset', 'Invalid original %s split metadata.', char(split));
    basePatients = [basePatients; ids]; %#ok<AGROW>
end
basePatients = unique(basePatients);
CV=[];
if ~isempty(o.cvPlanFile)
    CV=verify_cv_plan(o.cvPlanFile,baseModelFile,M,datasetFile,meta,D);
    basePatients=CV.TrainPatientIDs;
    if strcmp(CV.SplitUnit,'event')
        assert(eventRequested,'FeedbackHead:EventInput', ...
            'Event mode requires empty feedbackFile and mines only saved source training windows.');
        rows=mine_event_feedback(CV,o);
        patient=patient_key(rows.PatientID); role=rows.Split; y=double(rows.Label);
        trainRows=(1:height(rows)).'; testRows=zeros(0,1);
        trainPatients=unique(patient); testPatients=strings(0,1);
    else
        assert(~eventRequested,'FeedbackHead:PatientInput','Patient mode requires a Step15a feedback MAT.');
        assert(all(ismember(trainPatients,CV.TrainPatientIDs)), ...
            'FeedbackHead:CVFeedbackLeakage', ...
            'Every feedback training patient must belong to this fold outer-training partition.');
    end
end
overlap = intersect(testPatients,basePatients);
assert(isempty(overlap), 'FeedbackHead:BaseExposure', ...
    ['%d feedback test patient(s) already occur in the base-model training cohort. ' ...
    'Removing replay rows cannot undo that prior exposure; choose independent test patients.'], numel(overlap));
originalTrainPatient = patient_key(D.subject_id_train);
originalY = double(D.y_train(:));
available = ~ismember(originalTrainPatient,testPatients);
if ~isempty(CV)
    if strcmp(CV.SplitUnit,'event')
        available=false(size(originalY));
        allowed=CV.Ledger.SourceSplit==1 & CV.Ledger.Fold~=CV.Fold;
        available(double(CV.Ledger.SourceRow(allowed)))=true;
    else
        available=available & ismember(originalTrainPatient,CV.TrainPatientIDs);
    end
end
zero = find(available & originalY==0); one = find(available & originalY==1);
count = min([o.replayPerClass numel(zero) numel(one)]);
assert(count>=1, 'FeedbackHead:Replay', 'Original training replay needs both classes.');
stream = RandStream('mt19937ar','Seed',double(o.rngSeed));
replayRows = sort([zero(randperm(stream,numel(zero),count)); ...
    one(randperm(stream,numel(one),count))]);

networkFields = {'bestNet','netFinal','net'};
networkFields = networkFields(isfield(M,networkFields));
assert(~isempty(networkFields), 'FeedbackHead:Network', 'The base bundle contains no network.');
net = M.(networkFields{1});
assert(isa(net,'dlnetwork') && numel(net.InputNames)==1 && numel(net.OutputNames)==1, ...
    'FeedbackHead:Network', 'Expected a single-input, single-output dlnetwork.');
net = dlupdate(@gather,net);
state = net.State;
for k=1:height(state), state.Value{k}=gather(state.Value{k}); end
net.State = state;
[featureName,headName,weightRow,biasRow] = identify_head(net,o);
learnables = net.Learnables;
W0 = double(gather(extractdata(learnables.Value{weightRow})));
b0 = double(gather(extractdata(learnables.Value{biasRow})));
assert(size(W0,1)==2 && numel(b0)==2, 'FeedbackHead:Head', 'Expected a two-class FC layer.');
width = size(W0,2);
fprintf('\nFrozen feature layer: %s | trainable head: %s | features=%d\n',featureName,headName,width);
fprintf('Feedback train: %d windows/%d patients | eligible test: %d windows/%d patients.\n', ...
    numel(trainRows),numel(unique(patient(trainRows))),numel(testRows),numel(unique(patient(testRows))));
fprintf('Original X_train replay: %d per class.\n',count);
if isempty(CV)
    fprintf('Original val/test are not evaluated as unseen data.\n');
else
    fprintf('CV fold %d (%s): replay and feedback restricted to outer training partition.\n',CV.Fold,CV.SplitUnit);
end
if eventRequested
    trainFeatures=extract_ledger_features(net,source,rows,featureName,width,o.miniBatchSize);
else
    trainFeatures = extract_features(net,feedback,'X',trainRows,featureName,width,o.miniBatchSize);
end
replayFeatures = extract_features(net,source,'X_train',replayRows,featureName,width,o.miniBatchSize);
checkRows = trainRows(1:min(numel(trainRows),o.miniBatchSize));
if eventRequested, checkX=read_ledger_epochs(source,rows(checkRows,:));
else, checkX = read_epochs(feedback,'X',checkRows);
end
check_head_parity(net,checkX,trainFeatures(:,1:numel(checkRows)),W0,b0);
if eventRequested
    difference=abs(head_probability(W0,b0,trainFeatures)-rows.TrainingBaseModelP);
    CV.TrainingBaseProbabilityMaxAbsDifference=max(difference);
    assert(CV.TrainingBaseProbabilityMaxAbsDifference<=1e-4,'FeedbackHead:CVTrainParity', ...
        'Selected training source rows do not reproduce saved pTrain (max difference %.9g). No model was saved.', ...
        CV.TrainingBaseProbabilityMaxAbsDifference);
    fprintf('Selected source feedback pTrain parity: max difference %.9g.\n',CV.TrainingBaseProbabilityMaxAbsDifference);
end
fitFeatures = [trainFeatures replayFeatures];
fitY = [y(trainRows); originalY(replayRows)];
sampleWeight = zeros(size(fitY));
isFeedback = [true(numel(trainRows),1); false(numel(replayRows),1)];
for label=0:1
    feedbackClass=fitY==label & isFeedback;
    replayClass=fitY==label & ~isFeedback;
    fraction=o.feedbackFraction;
    if ~any(feedbackClass), fraction=0; end
    if any(feedbackClass), sampleWeight(feedbackClass)=0.5*fraction/nnz(feedbackClass); end
    sampleWeight(replayClass)=0.5*(1-fraction)/nnz(replayClass);
    fprintf('Class %d fitting weight: feedback %.3f (%d windows), replay %.3f (%d windows).\n', ...
        label,sum(sampleWeight(feedbackClass)),nnz(feedbackClass),sum(sampleWeight(replayClass)),nnz(replayClass));
end
[deltaW,deltaB,fitInfo] = fit_anchored_head(fitFeatures,fitY,sampleWeight, ...
    W0(2,:)-W0(1,:),b0(2)-b0(1),o);
assert(fitInfo.Converged, 'FeedbackHead:Convergence', ...
    'Head fitting did not converge; no model was saved. Increase maxIterations or inspect feature conditioning.');
commonW = mean(W0,1); commonB = mean(b0);
W = [commonW-0.5*deltaW; commonW+0.5*deltaW];
b = [commonB-0.5*deltaB; commonB+0.5*deltaB];
replacement = learnables;
replacement.Value{weightRow} = dlarray(cast(W,'like',extractdata(learnables.Value{weightRow})));
replacement.Value{biasRow} = dlarray(reshape(cast(b,'like',extractdata(learnables.Value{biasRow})),size(b0)));
adapted = dlupdate(@(~,value) value,net,replacement);
assert_frozen(net,adapted,weightRow,biasRow);
check_head_parity(adapted,checkX,trainFeatures(:,1:numel(checkRows)),W,b);

outerWindowScores=table(); outerWindowSummary=table();
if ~isempty(CV) && o.scoreOuterTest
    outer=CV.Ledger(CV.Ledger.Fold==CV.Fold,:);
    outerFeatures=extract_ledger_features(net,source,outer,featureName,width,o.miniBatchSize);
    recomputed=head_probability(W0,b0,outerFeatures);
    CV.BaseProbabilityMaxAbsDifference=max(abs(recomputed-CV.SavedTestP));
    assert(CV.BaseProbabilityMaxAbsDifference<=1e-4, 'FeedbackHead:CVBaseParity', ...
        ['Original fold pTest does not match frozen-network predictions (max difference %.9g). ' ...
        'Check source epochs, row order, model and trainer softmax convention; no model was saved.'], ...
        CV.BaseProbabilityMaxAbsDifference);
    outerWindowScores=outer(:,{'Subject','EventUID','Label','Fold'});
    if strcmp(CV.SplitUnit,'event'), outerWindowScores.EventGroup=outer.EventGroup; end
    % Preserve the exact published baseline after independently verifying it.
    outerWindowScores.BaseModelP=CV.SavedTestP;
    outerWindowScores.AdaptedModelP=head_probability(W,b,outerFeatures);
    outerWindowSummary=window_metrics(double(outer.Label),outerWindowScores.BaseModelP, ...
        outerWindowScores.AdaptedModelP,o.decisionThreshold);
    fprintf('\nCV fold %d held-out labeled-window diagnostics; base pTest max difference %.9g:\n', ...
        CV.Fold,CV.BaseProbabilityMaxAbsDifference);
    disp(outerWindowSummary);
    clear outerFeatures
end

diagnosticRows = trainRows;
diagnosticFeatures = trainFeatures;
if o.evaluateFeedbackTest && ~isempty(testRows)
    testFeatures = extract_features(net,feedback,'X',testRows,featureName,width,o.miniBatchSize);
    diagnosticRows = [diagnosticRows; testRows];
    diagnosticFeatures = [diagnosticFeatures testFeatures];
end
baseP = head_probability(W0,b0,diagnosticFeatures);
adaptedP = head_probability(W,b,diagnosticFeatures);
feedbackWindowDiagnostics = table(diagnosticRows,patient(diagnosticRows),role(diagnosticRows), ...
    y(diagnosticRows),baseP,adaptedP,'VariableNames', ...
    {'FeedbackRow','PatientID','Split','Label','BaseModelP','AdaptedModelP'});
feedbackStamp=[];
if eventRequested
    provenance={'EventUID','EventGroup','SourceSplit','SourceRow','LedgerRow', ...
        'OriginalTrainingRow','TrainingBaseModelP','Source'};
    for k=1:numel(provenance)
        feedbackWindowDiagnostics.(provenance{k})=rows.(provenance{k})(diagnosticRows);
    end
else
    feedbackStamp=file_stamp(feedbackFile);
end
feedbackAdaptationInfo = struct('Version','frozen_gap_anchored_fc_v1', ...
    'BaseModelFile',baseModelFile,'BaseModelStamp',file_stamp(baseModelFile), ...
    'BaseModelEpoch',baseModelEpoch, ...
    'BestEpochProvenance','original_frozen_feature_extractor_checkpoint', ...
    'HeadTrainingDescription','FC head fitted by optimizer to convergence; no epoch-based head selection.', ...
    'FeedbackFile',feedbackFile,'FeedbackStamp',feedbackStamp, ...
    'SourceDatasetFile',datasetFile,'SourceDatasetStamp',file_stamp(datasetFile), ...
    'FeedbackTrainPatientIDs',unique(patient(trainRows)), ...
    'FeedbackTestPatientIDs',testPatients,'ReplayPatientIDs',unique(originalTrainPatient(replayRows)), ...
    'BaseModelPatientIDs',basePatients,'FeedbackTrainRows',trainRows, ...
    'FeedbackTestRows',testRows,'OriginalReplayRows',replayRows, ...
    'FeatureLayer',featureName,'HeadLayer',headName,'Options',o,'Fit',fitInfo, ...
    'Created',datestr(now,30),'DiagnosticScope','Labeled windows only; no continuous false-alarm rate');
if ~isempty(CV)
    cvReplayProvenance=rmfield(CV,intersect(fieldnames(CV),{'Ledger','SavedTestP','SavedTrainP'}));
    cvReplayProvenance.ReplaySourceVariable='X_train';
    cvReplayProvenance.OriginalReplayRows=replayRows;
    cvReplayProvenance.OuterScoringPerformed=logical(o.scoreOuterTest);
    cvReplayProvenance.BaseProbabilityTolerance=1e-4;
    cvReplayProvenance.BaseModelPSource='Saved fold checkpoint pTest, independently verified from original source epochs';
    if eventRequested
        cvReplayProvenance.MinedFeedbackRows=rows;
        sourceLedgerRows=find(CV.Ledger.SourceSplit==1);
        [found,index]=ismember(replayRows,double(CV.Ledger.SourceRow(sourceLedgerRows)));
        assert(all(found),'FeedbackHead:EventReplay','A replay row is absent from the original ledger.');
        cvReplayProvenance.ReplayLedgerRows=sourceLedgerRows(index);
        cvReplayProvenance.ReplayMinedOverlapCount=nnz(ismember(sourceLedgerRows(index),rows.LedgerRow));
        cvReplayProvenance.ReplayPolicy='Balanced original X_train outer-training rows; mined rows remain eligible for replay';
        fprintf('Replay includes %d already-mined feedback rows (reported, not excluded).\n',cvReplayProvenance.ReplayMinedOverlapCount);
    end
    feedbackAdaptationInfo.CV=cvReplayProvenance;
end
R = struct('OutModelFile',outModelFile,'AdaptationInfo',feedbackAdaptationInfo, ...
    'WindowDiagnostics',feedbackWindowDiagnostics,'TrainSummary',[], 'TestSummary',[]);
R.OuterWindowScores=outerWindowScores;
R.OuterWindowSummary=outerWindowSummary;
if eventRequested, R.MinedFeedbackRows=rows; end
for split=["train","test"]
    take=feedbackWindowDiagnostics.Split==split;
    if ~any(take), continue; end
    metric=window_metrics(feedbackWindowDiagnostics.Label(take), ...
        feedbackWindowDiagnostics.BaseModelP(take),feedbackWindowDiagnostics.AdaptedModelP(take),o.decisionThreshold);
    if split=="train", R.TrainSummary=metric; else, R.TestSummary=metric; end
    fprintf('\n%s feedback labeled-window diagnostics (threshold %.3f):\n',char(split),o.decisionThreshold);
    disp(metric);
end
fprintf('Only FC weights/bias changed; all other learnables and network state are unchanged.\n');

% Copy deployment metadata, never present stale base scores/losses as adapted results.
% bestEpoch retains the real frozen feature-extractor epoch; the head has no epoch count.
bundle=struct('bestNet',adapted,'bestEpoch',baseModelEpoch, ...
    'normalizationC',M.normalizationC,'spikeScoutMeta',meta, ...
    'feedbackAdaptationInfo',feedbackAdaptationInfo,'feedbackWindowDiagnostics',feedbackWindowDiagnostics);
if ~isempty(CV)
    bundle.analysisFold=M.analysisFold;
    bundle.OuterWindowScores=outerWindowScores;
    bundle.OuterWindowSummary=outerWindowSummary;
    if eventRequested, bundle.MinedFeedbackRows=rows; end
end
aliases={'opts','FsModel','Cmodel','Tmodel','chanLabels','preprocessSpec','windowSec','winSec','datasetFile','bpFreq','bpOrder'};
for k=1:numel(aliases), if isfield(M,aliases{k}), bundle.(aliases{k})=M.(aliases{k}); end, end
bundle.FsModel=meta.FsModel; bundle.Cmodel=meta.Cmodel; bundle.Tmodel=meta.Tmodel;
bundle.chanLabels=meta.chanLabels; bundle.preprocessSpec=meta.preprocessSpec; bundle.windowSec=meta.windowSec;
if ~isfield(bundle,'opts') || ~isstruct(bundle.opts), bundle.opts=struct(); end
bundle.opts.feedbackAdaptationVersion=feedbackAdaptationInfo.Version;
bundle.opts.feedbackBaseModelFile=baseModelFile;
folder=fileparts(outModelFile); if isempty(folder), folder=pwd; end
if ~isfolder(folder), mkdir(folder); end
stage=[tempname(folder) '.mat'];
cleanup=onCleanup(@() delete_if_exists(stage)); %#ok<NASGU>
save(stage,'-struct','bundle','-v7.3');
assert(~isfile(outModelFile)&&~isfolder(outModelFile), 'FeedbackHead:Exists', 'Output appeared during fitting; refusing overwrite.');
stagePath=java.io.File(stage); destination=java.io.File(outModelFile);
javaMethod('move','java.nio.file.Files',stagePath.toPath(),destination.toPath(),javaArray('java.nio.file.CopyOption',0));
fprintf('Saved separate adapted SpikeScout bundle:\n%s\n',outModelFile);
end

function o=defaults(in)
o=struct('datasetFileOverride','','miniBatchSize',64,'replayPerClass',512, ...
    'rngSeed',20261124,'anchorLambda',0.1,'feedbackFraction',0.5, ...
    'maxIterations',100,'gradientTolerance',1e-7,'decisionThreshold',0.9, ...
    'evaluateFeedbackTest',true,'featureLayer','','headLayer','', ...
    'cvPlanFile','','scoreOuterTest',true,'eventPositiveCutoff',0.60, ...
    'eventNegativeCutoff',0.75,'eventIncludeNegatives',true);
assert(isstruct(in)&&isscalar(in),'FeedbackHead:Options','Options must be one struct.');
names=fieldnames(in);
for k=1:numel(names)
    assert(isfield(o,names{k}),'FeedbackHead:Options','Unknown option: %s',names{k});
    o.(names{k})=in.(names{k});
end
for name={'miniBatchSize','replayPerClass','maxIterations'}
    validateattributes(o.(name{1}),{'numeric'},{'scalar','integer','positive','finite'});
end
for name={'anchorLambda','gradientTolerance'}
    validateattributes(o.(name{1}),{'numeric'},{'scalar','positive','finite'});
end
validateattributes(o.rngSeed,{'numeric'},{'scalar','integer','>=',0,'<=',2^32-1});
validateattributes(o.decisionThreshold,{'numeric'},{'scalar','>=',0,'<=',1,'finite'});
validateattributes(o.feedbackFraction,{'numeric'},{'scalar','>',0,'<',1,'finite'});
for name={'eventPositiveCutoff','eventNegativeCutoff'}
    validateattributes(o.(name{1}),{'numeric'},{'scalar','real','>=',0,'<=',1,'finite'});
end
assert(isscalar(o.eventIncludeNegatives)&&ismember(o.eventIncludeNegatives,[0 1]), ...
    'FeedbackHead:Options','eventIncludeNegatives must be true or false.');
assert(isscalar(o.evaluateFeedbackTest)&&ismember(o.evaluateFeedbackTest,[0 1]), ...
    'FeedbackHead:Options','evaluateFeedbackTest must be true or false.');
assert(isscalar(o.scoreOuterTest)&&ismember(o.scoreOuterTest,[0 1]), ...
    'FeedbackHead:Options','scoreOuterTest must be true or false.');
assert(ischar(o.cvPlanFile)||(isstring(o.cvPlanFile)&&isscalar(o.cvPlanFile)), ...
    'FeedbackHead:Options','cvPlanFile must be one path or empty.');
end

function assert_same_base(path,F)
saved=char(F.baseModelFile);
if ~strcmp(path_key(saved),path_key(path))
    [~,a,ax]=fileparts(saved); [~,b,bx]=fileparts(path);
    assert(strcmp([a ax],[b bx])&&isfield(F,'baseModelStamp'), ...
        'FeedbackHead:BaseModel','Feedback was extracted with another base model.');
end
if isfield(F,'baseModelStamp')
    assert(isequal(double(F.baseModelStamp(:).'),file_stamp(path)), ...
        'FeedbackHead:BaseModel','Base model file stamp changed since feedback extraction. Rebuild feedback with this exact model.');
end
end

function CV=verify_cv_plan(planFile,modelFile,M,datasetFile,meta,D)
planFile=existing_path(char(planFile));
P=load(planFile,'spec');
assert(isfield(P,'spec')&&isstruct(P.spec)&&isscalar(P.spec)&& ...
    all(isfield(P.spec,{'Version','DatasetFile','DatasetStamp','Ledger','Settings'}))&& ...
    any(strcmp(char(P.spec.Version),{'pooled_4train_1test_v1','pooled_eventgroup_4train_1test_v1'})), ...
    'FeedbackHead:CVPlan','Expected the saved patient or event-group CV analysis_plan.mat.');
spec=P.spec;
byEvent=strcmp(char(spec.Version),'pooled_eventgroup_4train_1test_v1');
assert(strcmp(path_key(spec.DatasetFile),path_key(meta.sourceDatasetFile))&& ...
    isequal(double(spec.DatasetStamp(:).'),file_stamp(datasetFile)), ...
    'FeedbackHead:CVDataset','CV plan source dataset/path stamp does not match the base and original arrays.');
assert(all(isfield(M,{'analysisFold','pTest','opts'}))&&isstruct(M.analysisFold)&& ...
    isscalar(M.analysisFold)&&all(isfield(M.analysisFold,{'Fold','RefitEpochs'})), ...
    'FeedbackHead:CVModel','Supply a completed original outer-fold refit checkpoint.');
fold=double(M.analysisFold.Fold);
assert(isnumeric(M.analysisFold.Fold)&&isreal(fold)&&isscalar(fold)&& ...
    isfinite(fold)&&ismember(fold,1:5)&&M.analysisFold.RefitEpochs==M.bestEpoch, ...
    'FeedbackHead:CVModel','Invalid outer fold or refit duration.');
if byEvent
    assert(isfield(M.analysisFold,'SplitUnit')&&strcmp(char(M.analysisFold.SplitUnit),'event'), ...
        'FeedbackHead:CVModel','An event-group plan requires its original event-group fold checkpoint.');
elseif isfield(M.analysisFold,'SplitUnit')
    assert(strcmp(char(M.analysisFold.SplitUnit),'patient'), ...
        'FeedbackHead:CVModel','Event-group checkpoints cannot be used as patient-CV bases.');
end
expected=fullfile(fileparts(planFile),sprintf('fold_%02d',fold),'model.mat');
assert(isfile(expected)&&strcmp(path_key(existing_path(modelFile)),path_key(existing_path(expected))), ...
    'FeedbackHead:CVModel','Base must be the plan folder fold_%02d/model.mat checkpoint.',fold);
required={'fixedEpochTraining','evaluateHeldOutTest','evaluateTestDuringTraining', ...
    'numEpochs','applySoftmaxToOutput','architectureModelFile','rngSeed'};
assert(isstruct(M.opts)&&isscalar(M.opts)&&all(isfield(M.opts,required))&& ...
    isequal(M.opts.fixedEpochTraining,true)&&isequal(M.opts.evaluateHeldOutTest,true)&& ...
    isequal(M.opts.evaluateTestDuringTraining,false)&&M.opts.numEpochs==M.bestEpoch&& ...
    isequal(M.opts.applySoftmaxToOutput,false)&& ...
    all(isfield(spec.Settings,{'architectureModelFile','rngSeed'}))&& ...
    strcmp(path_key(M.opts.architectureModelFile),path_key(spec.Settings.architectureModelFile))&& ...
    M.opts.rngSeed==spec.Settings.rngSeed+fold, ...
    'FeedbackHead:CVRecipe','Checkpoint is not the completed refit from this CV recipe.');
ledger=spec.Ledger;
required={'SourceSplit','SourceRow','Subject','Label','EventUID','Fold'};
assert(istable(ledger)&&all(ismember(required,ledger.Properties.VariableNames))&&height(ledger)>0, ...
    'FeedbackHead:CVLedger','CV plan has no usable original-row ledger.');
assert(isnumeric(ledger.SourceSplit)&&isnumeric(ledger.SourceRow)&& ...
    isnumeric(ledger.Label)&&isnumeric(ledger.Fold)&& ...
    all(ismember(ledger.SourceSplit,[1 2 3]))&&all(ismember(ledger.Label,[0 1]))&& ...
    all(ismember(ledger.Fold,1:5)), 'FeedbackHead:CVLedger','Invalid source split, label or fold in ledger.');
ids=patient_key(ledger.Subject); uids=string(ledger.EventUID);
assert(all(~ismissing(ids)&strlength(ids)>0)&& ...
    all(~ismissing(uids)&strlength(uids)>0)&&numel(unique(uids))==height(ledger), ...
    'FeedbackHead:CVLedger','Missing patient IDs or missing/duplicate event UIDs.');
if ~byEvent
    for patient=unique(ids).'
        assert(numel(unique(ledger.Fold(ids==patient)))==1, ...
            'FeedbackHead:CVLeakage','A patient occurs in different CV folds.');
    end
end
roles={'train','val','test'};
for split=1:3
    role=roles{split}; take=find(ledger.SourceSplit==split);
    sourceRow=double(ledger.SourceRow(take));
    labels=double(D.(['y_' role])(:));
    sourceIDs=patient_key(D.(['subject_id_' role]));
    sourceUIDs=string(D.(['event_uid_' role])(:));
    assert(numel(sourceUIDs)==numel(labels)&&numel(sourceRow)==numel(labels)&& ...
        all(isfinite(sourceRow)&sourceRow==fix(sourceRow)&sourceRow>=1&sourceRow<=numel(labels))&& ...
        numel(unique(sourceRow))==numel(labels), ...
        'FeedbackHead:CVLedger','CV ledger does not cover original %s rows exactly once.',role);
    assert(all(double(ledger.Label(take))==labels(sourceRow))&& ...
        all(ids(take)==sourceIDs(sourceRow))&&all(uids(take)==sourceUIDs(sourceRow)), ...
        'FeedbackHead:CVLedger','CV ledger labels/patients/event UIDs do not align with original %s rows.',role);
end
outer=ledger.Fold==fold;
trainPatients=unique(ids(~outer)); testPatients=unique(ids(outer));
assert(any(outer)&&any(~outer),'FeedbackHead:CVLedger','Both outer training and test partitions are required.');
if byEvent
    assert(ismember('EventGroup',ledger.Properties.VariableNames)&& ...
        isnumeric(ledger.EventGroup)&&iscolumn(ledger.EventGroup)&& ...
        all(isfinite(ledger.EventGroup)&ledger.EventGroup==fix(ledger.EventGroup)&ledger.EventGroup>0), ...
        'FeedbackHead:EventGroups','Event CV requires positive integer ledger EventGroup IDs.');
    assert(size(unique([ledger.EventGroup ledger.Fold],'rows'),1)==numel(unique(ledger.EventGroup)), ...
        'FeedbackHead:EventLeakage','An EventGroup occurs in multiple CV folds.');
    assert(exist('Step14j_Group_Transient_Events','file')==2, ...
        'FeedbackHead:EventHelper','Add Step14j_Group_Transient_Events from the original CV pipeline.');
    groups=Step14j_Group_Transient_Events(datasetFile,ledger,meta.FsModel,meta.windowSec);
    assert(isequal(double(groups(:)),double(ledger.EventGroup(:))), ...
        'FeedbackHead:EventGroups','Recomputed overlapping-window groups differ from the saved CV ledger.');
else
    assert(isempty(intersect(trainPatients,testPatients)), ...
        'FeedbackHead:CVLeakage','Outer training and test patients must be disjoint.');
end
saved=double(M.pTest(:));
assert(numel(saved)==nnz(outer)&&all(isfinite(saved)&saved>=0&saved<=1), ...
    'FeedbackHead:CVTestScores','Saved pTest does not match the outer-test ledger rows.');
CV=struct('Version',char(spec.Version),'PlanFile',planFile,'PlanStamp',file_stamp(planFile), ...
    'Fold',fold,'BaseFoldCheckpoint',existing_path(modelFile), ...
    'SourceDatasetFile',datasetFile,'SourceDatasetStamp',file_stamp(datasetFile), ...
    'TrainPatientIDs',trainPatients,'OuterTestPatientIDs',testPatients, ...
    'Ledger',ledger,'SavedTestP',saved,'BaseProbabilityMaxAbsDifference',NaN, ...
    'TrainerProbabilityFormula','Inference predict output row2; applySoftmaxToOutput=false');
CV.SplitUnit='patient';
if byEvent
    assert(isfield(M,'pTrain'),'FeedbackHead:EventTrainScores','Event checkpoint needs original-order pTrain.');
    training=double(M.pTrain(:));
    assert(numel(training)==nnz(~outer)&&all(isfinite(training)&training>=0&training<=1), ...
        'FeedbackHead:EventTrainScores','Saved pTrain does not align with all source outer-training ledger windows.');
    CV.SplitUnit='event';
    CV.SavedTrainP=training;
    CV.OuterTrainingEventGroups=unique(ledger.EventGroup(~outer));
    CV.OuterTestEventGroups=unique(ledger.EventGroup(outer));
    CV.EventGroupHelper=which('Step14j_Group_Transient_Events');
    CV.EventGroupHelperStamp=file_stamp(CV.EventGroupHelper);
    CV.TrainingBaseProbabilityMaxAbsDifference=NaN;
end
end

function rows=mine_event_feedback(CV,o)
training=find(CV.Ledger.Fold~=CV.Fold);
L=CV.Ledger(training,:); p=CV.SavedTrainP;
positive=double(L.Label)==1 & p<o.eventPositiveCutoff;
negative=logical(o.eventIncludeNegatives) & double(L.Label)==0 & p>=o.eventNegativeCutoff;
take=find(positive|negative);
assert(~isempty(take),'FeedbackHead:EventMining', ...
    'No original outer-training windows satisfy the fixed feedback cutoffs; no adapted model was saved.');
selected=L(take,:);
source=repmat("event_low_score_marked",numel(take),1);
source(negative(take))="event_high_score_reference_negative";
rows=table(patient_key(selected.Subject),double(selected.Label),repmat("train",numel(take),1), ...
    true(numel(take),1),source,string(selected.EventUID),double(selected.EventGroup), ...
    double(selected.SourceSplit),double(selected.SourceRow),training(take),take,p(take), ...
    'VariableNames',{'PatientID','Label','Split','Eligible','Source','EventUID','EventGroup', ...
    'SourceSplit','SourceRow','LedgerRow','OriginalTrainingRow','TrainingBaseModelP'});
assert(all(CV.Ledger.Fold(rows.LedgerRow)~=CV.Fold)&& ...
    isempty(intersect(rows.EventGroup,CV.OuterTestEventGroups)), ...
    'FeedbackHead:EventLeakage','A mined feedback row overlaps an outer-test EventGroup.');
fprintf('Mined original source training windows: %d low-score marked; %d high-score reference-negative.\n', ...
    nnz(positive),nnz(negative));
end

function path=existing_path(path)
assert(isfile(path),'FeedbackHead:CVPath','Required CV file not found: %s',path);
[ok,entry]=fileattrib(path);
assert(ok&&isscalar(entry),'FeedbackHead:CVPath','Cannot resolve one CV file: %s',path);
path=entry.Name;
end

function [feature,head,wr,br]=identify_head(net,o)
layers=net.Layers; names={layers.Name};
head=char(o.headLayer); feature=char(o.featureLayer);
if isempty(head)
    if any(strcmp(names,'fc')), head='fc';
    else
        take=arrayfun(@(x) contains(class(x),'FullyConnectedLayer')&&x.OutputSize==2,layers);
        assert(nnz(take)==1,'FeedbackHead:Architecture','Specify the two-class options.headLayer.');
        head=layers(find(take,1)).Name;
    end
end
if isempty(feature)
    if any(strcmp(names,'gap')), feature='gap';
    else
        take=arrayfun(@(x) contains(class(x),'GlobalAveragePooling'),layers);
        assert(nnz(take)==1,'FeedbackHead:Architecture','Specify options.featureLayer at global average pooling.');
        feature=layers(find(take,1)).Name;
    end
end
assert(any(strcmp(names,head))&&any(strcmp(names,feature)), ...
    'FeedbackHead:Architecture','Requested feature/head layer is absent.');
assert(contains(class(layers(strcmp(names,feature))),'GlobalAveragePooling'), ...
    'FeedbackHead:Architecture','featureLayer must be the frozen global average pooling output.');
connections=net.Connections;
from=regexprep(string(connections.Source),'/.*$','');
to=regexprep(string(connections.Destination),'/.*$','');
current=string(head);
for k=1:numel(layers)
    incoming=find(to==current);
    assert(numel(incoming)==1,'FeedbackHead:Architecture','Expected one path from GAP to FC.');
    current=from(incoming);
    if current==string(feature), break; end
    layer=layers(strcmp(names,char(current)));
    assert(isscalar(layer)&&contains(class(layer),'DropoutLayer'), ...
        'FeedbackHead:Architecture','Only inference-identity dropout is allowed between GAP and FC.');
end
assert(current==string(feature),'FeedbackHead:Architecture','Could not trace GAP to the classifier.');
L=net.Learnables;
wr=find(string(L.Layer)==string(head)&string(L.Parameter)=="Weights");
br=find(string(L.Layer)==string(head)&string(L.Parameter)=="Bias");
assert(isscalar(wr)&&isscalar(br)&&nnz(string(L.Layer)==string(head))==2, ...
    'FeedbackHead:Architecture','Expected only FC Weights and Bias learnables in the head.');
end

function F=extract_features(net,source,variable,rows,layer,width,batchSize)
F=zeros(width,numel(rows),'double');
for first=1:batchSize:numel(rows)
    local=first:min(first+batchSize-1,numel(rows)); selected=rows(local);
    X=read_epochs(source,variable,selected);
    assert(all(isfinite(X(:))),'FeedbackHead:Waveforms','Nonfinite normalized input epoch.');
    dlF=predict(net,make_input(net,X),'Outputs',layer);
    F(:,local)=feature_matrix(dlF,width,numel(local));
end
assert(all(isfinite(F(:))),'FeedbackHead:Features','Nonfinite frozen features.');
end

function F=extract_ledger_features(net,source,ledger,layer,width,batchSize)
F=zeros(width,height(ledger),'double'); names={'X_train','X_val','X_test'};
for split=1:3
    positions=find(ledger.SourceSplit==split);
    if isempty(positions), continue; end
    F(:,positions)=extract_features(net,source,names{split}, ...
        double(ledger.SourceRow(positions)),layer,width,batchSize);
end
end

function X=read_ledger_epochs(source,ledger)
X=zeros(height(ledger),306,151,'single'); names={'X_train','X_val','X_test'};
for split=1:3
    positions=find(ledger.SourceSplit==split);
    if isempty(positions), continue; end
    X(positions,:,:)=read_epochs(source,names{split},double(ledger.SourceRow(positions)));
end
end

function X=read_epochs(source,variable,rows)
% matfile disk indexing uses contiguous slabs; arbitrary selection is in RAM.
rows=double(rows(:)); dims=size(source,variable); slabSize=64;
assert(all(isfinite(rows)&rows==round(rows)&rows>=1&rows<=dims(1)), ...
    'FeedbackHead:Rows','An epoch row index is outside the source array.');
X=zeros(numel(rows),306,151,'single');
block=floor((rows-1)/slabSize);
for value=reshape(unique(block),1,[])
    first=value*slabSize+1; last=min(first+slabSize-1,dims(1));
    switch variable
        case 'X_train', slab=source.X_train(first:last,1:306,1:151);
        case 'X_val', slab=source.X_val(first:last,1:306,1:151);
        case 'X_test', slab=source.X_test(first:last,1:306,1:151);
        case 'X', slab=source.X(first:last,1:306,1:151);
        otherwise, error('FeedbackHead:Variable','Unexpected epoch variable: %s',variable);
    end
    take=find(block==value);
    X(take,:,:)=slab(rows(take)-first+1,:,:);
end
end

function X=make_input(net,X)
if contains(class(net.Layers(1)),'SequenceInputLayer')
    X=dlarray(permute(single(X),[2 3 1]),'CTB');
elseif contains(class(net.Layers(1)),'ImageInputLayer')
    X=reshape(single(X),[size(X,1) 306 151 1]);
    X=dlarray(permute(X,[2 3 4 1]),'SSCB');
else
    error('FeedbackHead:Input','Unsupported input layer.');
end
end

function F=feature_matrix(value,width,batch)
c=finddim(value,'C'); b=finddim(value,'B');
assert(isscalar(c)&&isscalar(b)&&c~=b,'FeedbackHead:Features','Expected channel and batch dimensions.');
data=gather(extractdata(value)); n=max([ndims(data) c b]);
order=[c b setdiff(1:n,[c b],'stable')];
assert(size(data,c)==width&&size(data,b)==batch&&numel(data)==width*batch, ...
    'FeedbackHead:Features','Expected one pooled feature vector per epoch.');
F=double(reshape(permute(data,order),width,batch));
end

function check_head_parity(net,X,F,W,b)
prob=feature_matrix(predict(net,make_input(net,X)),2,size(X,1));
assert(all(isfinite(prob(:))&prob(:)>=0&prob(:)<=1)&& ...
    all(abs(sum(prob,1)-1)<1e-4)&& ...
    max(abs(prob(2,:).'-head_probability(W,b,F)))<5e-5, ...
    'FeedbackHead:Parity','Frozen GAP/FC calculation does not match network class-2 softmax output.');
end

function [deltaW,deltaB,info]=fit_anchored_head(F,y,w,initialW,initialB,o)
center=mean(F,2); scale=std(F,0,2); scale(~isfinite(scale)|scale<1e-8)=1;
Z=[bsxfun(@rdivide,bsxfun(@minus,F,center),scale); ones(1,size(F,2))];
anchor=[initialW(:).*scale; initialB+initialW*center];
beta=anchor; penalty=o.anchorLambda*ones(size(beta));
initialLoss=objective(beta,Z,y,w,anchor,penalty); converged=false;
for iteration=1:o.maxIterations
    p=sigmoid(Z.'*beta);
    gradient=Z*(w.*(p-y))+penalty.*(beta-anchor);
    if norm(gradient,Inf)<=o.gradientTolerance, converged=true; break; end
    hessian=bsxfun(@times,Z,(w.*p.*(1-p)).')*Z.'+diag(penalty);
    step=hessian\gradient;
    old=objective(beta,Z,y,w,anchor,penalty); rate=1; accepted=false;
    for trial=1:40
        proposed=beta-rate*step;
        loss=objective(proposed,Z,y,w,anchor,penalty);
        if isfinite(loss)&&loss<=old-1e-4*rate*(gradient.'*step)
            beta=proposed; accepted=true; break;
        end
        rate=rate/2;
    end
    if ~accepted, break; end
end
gradient=Z*(w.*(sigmoid(Z.'*beta)-y))+penalty.*(beta-anchor);
converged=converged||norm(gradient,Inf)<=o.gradientTolerance;
deltaW=(beta(1:end-1)./scale).'; deltaB=beta(end)-deltaW*center;
info=struct('Converged',converged,'Iterations',iteration, ...
    'InitialObjective',initialLoss,'FinalObjective',objective(beta,Z,y,w,anchor,penalty), ...
    'GradientInfinityNorm',norm(gradient,Inf),'AnchorLambda',o.anchorLambda, ...
    'FeatureCenter',center,'FeatureScale',scale,'Anchor',anchor,'FittedBeta',beta, ...
    'FeedbackFraction',o.feedbackFraction, ...
    'Weighting','Equal total weight per class; feedbackFraction of each available class goes to feedback, otherwise all replay');
end

function loss=objective(beta,Z,y,w,anchor,penalty)
logit=Z.'*beta;
loss=sum(w.*(max(logit,0)-y.*logit+log1p(exp(-abs(logit)))))+ ...
    0.5*sum(penalty.*(beta-anchor).^2);
end

function p=head_probability(W,b,F)
p=sigmoid((W(2,:)-W(1,:))*F+b(2)-b(1)).';
end

function p=sigmoid(value)
p=zeros(size(value)); pos=value>=0;
p(pos)=1./(1+exp(-value(pos)));
v=exp(value(~pos)); p(~pos)=v./(1+v);
end

function assert_frozen(base,adapted,wr,br)
A=base.Learnables; B=adapted.Learnables;
assert(isequal(A(:,1:2),B(:,1:2)),'FeedbackHead:Frozen','Network parameter structure changed.');
for k=setdiff(1:height(A),[wr br])
    assert(same_value(A.Value{k},B.Value{k}),'FeedbackHead:Frozen','A frozen parameter changed.');
end
A=base.State; B=adapted.State;
assert(isequal(A(:,1:2),B(:,1:2)),'FeedbackHead:Frozen','Network state structure changed.');
for k=1:height(A)
    assert(same_value(A.Value{k},B.Value{k}),'FeedbackHead:Frozen','Network state changed.');
end
end

function tf=same_value(a,b)
if isa(a,'dlarray'), a=extractdata(a); end
if isa(b,'dlarray'), b=extractdata(b); end
tf=isequaln(gather(a),gather(b));
end

function metric=window_metrics(y,base,adapted,threshold)
metric=table();
for model=1:2
    p=base; name="Base"; if model==2, p=adapted; name="Adapted"; end
    positive=y==1; flagged=p>=threshold; tp=nnz(flagged&positive);
    recall=NaN; precision=NaN; ap=NaN; auc=NaN;
    if any(positive), recall=tp/nnz(positive); end
    if any(flagged), precision=tp/nnz(flagged); end
    if any(positive)&&any(~positive)
        [sorted,order]=sort(p,'descend'); last=[find(diff(sorted)~=0);numel(p)];
        total=cumsum(y(order)==1); total=total(last);
        r=total/nnz(positive); pr=total./last;
        ap=sum(pr.*diff([0;r])); auc=trapz([0;(last-total)/nnz(~positive)],[0;r]);
    end
    metric=[metric;table(name,numel(y),nnz(positive),nnz(flagged), ...
        mean((p>=threshold)==positive),recall,precision,ap,auc, ...
        'VariableNames',{'Model','Windows','Marked','Flagged','Accuracy','Recall','Precision','AP','AUROC'})]; %#ok<AGROW>
end
end

function key=patient_key(value)
key=lower(strtrim(string(value(:))));
key=regexprep(key,'\s+','');
key=regexprep(key,'_run_?[0-9]+.*$','');
key=regexprep(key,'[^a-z0-9]','');
end

function key=channel_key(value)
key=regexprep(upper(strtrim(string(value(:)))),'\s+','');
end

function key=path_key(value)
key=strrep(strtrim(char(value)),'\','/');
if ~isempty(regexp(key,'^[A-Za-z]:','once'))||strncmp(key,'//',2), key=lower(key); end
end

function stamp=file_stamp(path)
entry=dir(path); assert(isscalar(entry),'FeedbackHead:File','Expected one file: %s',path);
stamp=[entry.bytes entry.datenum];
end

function delete_if_exists(path)
if isfile(path), delete(path); end
end
