function modelFile = run_Step14m_Train_Final_Pooled_Transient_C(cvDir, modelFile, cvCodeDir, pairedDatasetFile, backgroundDatasetFile)
% Refit the original CNN on the complete patient CV cohort for SpikeScout.
% The five patient-grouped CV refit durations determine a fixed epoch count.
% Use the completed CV directory for the training band (1-70 or 5-50 Hz).
% Example: modelFile = run_Step14m_Train_Final_Pooled_Transient_C;
% Pass cvCodeDir when the fixed-epoch trainer and writer are installed elsewhere.
% pairedDatasetFile transfers the same recipe to exactly paired 5-50 Hz data.
% Pass [], backgroundDatasetFile as inputs four/five to add reviewed 1-70 Hz
% background to the MR3 cohort with the same final training recipe.
if nargin < 1 || isempty(cvDir)
    cvDir = ['/data/MEG/Research/SpikeDetection/DL_model/' ...
        'cv_Pooled_Transient_4Train_1Test'];
end
planFile = fullfile(cvDir, 'analysis_plan.mat');
resultsFile = fullfile(cvDir, 'analysis_results.mat');
assert(isfile(planFile) && isfile(resultsFile), ...
    'Expected analysis_plan.mat and analysis_results.mat in %s.', char(cvDir));
P = load(planFile, 'spec');
S = load(resultsFile, 'R');
spec = P.spec;
R = S.R;
assert(strcmp(spec.Version, 'pooled_4train_1test_v1'), ...
    'Use the patient-grouped CV directory to set the final training recipe.');

ledger = spec.Ledger;
settings = spec.Settings;
datasetFile = char(spec.DatasetFile);
F = sortrows(R.FoldMetrics, 'Fold');
identity = {'Subject','EventUID','Label','Fold'};
assert(strcmp(R.DatasetFile, datasetFile) && isequaln(R.Settings, settings) && ...
    isequal(F.Fold, (1:5)') && ...
    isequaln(R.OutOfFold(:, identity), ledger(:, identity)), ...
    'The results must cover all five patient folds and every row of the saved plan.');
validateattributes(F.TrainingEpochs, {'numeric'}, ...
    {'column','numel',5,'real','finite','integer','positive','<=',settings.maxTuningEpochs});
epochs = median(F.TrainingEpochs);

assert(isequal(file_stamp(datasetFile), spec.DatasetStamp), ...
    'The pooled dataset differs from the one used in patient CV: %s', datasetFile);
assert(isequal(file_stamp(settings.architectureModelFile), spec.TemplateStamp), ...
    'The architecture template differs from the one used in patient CV: %s', ...
    settings.architectureModelFile);
meta = load(datasetFile, 'normalizationC','preprocessSpec','buildInfo', ...
    'chanLabels','FsModel','Cmodel','Tmodel');
prep = meta.preprocessSpec;
cv1to70 = isequal(prep.bpFreq, [1 70]) && strcmp(prep.lineNoiseMethod, 'notch') && ...
    isequal(prep.notchBandHz, [59 61]);
cv5to50 = isequal(prep.bpFreq, [5 50]) && strcmp(prep.lineNoiseMethod, 'none') && ...
    isempty(prep.notchBandHz);
assert(meta.buildInfo.complete && strcmp(meta.normalizationC.version, 'run_type_robust_v1') && ...
    isequal([meta.FsModel, meta.Cmodel, meta.Tmodel], [200 306 151]) && ...
    isequal(meta.buildInfo.windowSec, [-0.25 0.5]) && numel(meta.chanLabels) == 306 && ...
    prep.Fs == 200 && (cv1to70 || cv5to50), ...
    ['Expected a completed Normalization C dataset at 1-70 Hz with a 59-61 Hz notch, ' ...
     'or at 5-50 Hz with no notch.']);

patientCVDataset = datasetFile;
durationSource = 'median_patient_grouped_cv';
paired5to50 = nargin >= 4 && ~isempty(pairedDatasetFile);
withBackground = nargin >= 5 && ~isempty(backgroundDatasetFile);
assert(~(paired5to50 && withBackground), 'Supply only one alternate dataset.');
nBackground = 0;
if paired5to50
    assert(cv1to70, 'The optional paired dataset transfer requires a 1-70 Hz CV plan.');
    datasetFile = char(pairedDatasetFile);
    meta = read_paired_dataset(datasetFile, ledger, meta);
    durationSource = 'transferred_from_1_to_70_Hz_patient_grouped_cv';
elseif withBackground
    assert(cv1to70 && isfield(meta.buildInfo,'clinicalNoSpikeAddition'), ...
        'Use the completed 1-70 Hz MR3 subject CV plan as the background pilot reference.');
    datasetFile = char(backgroundDatasetFile);
    fprintf('Checking the original MR3 windows and the approved background additions.\n');
    [meta, ledger, nBackground] = read_background_dataset(datasetFile, patientCVDataset, ledger, meta);
    durationSource = 'transferred_from_mr3_patient_grouped_cv';
end
trainingDatasetStamp = file_stamp(datasetFile);

nPatients = numel(unique(ledger.Subject));
nWindows = height(ledger);
nTransient = nnz(ledger.Label == 1);
nNegative = nWindows - nTransient;
if nargin < 2 || isempty(modelFile)
    name = sprintf('Step14m_Pooled_Transient_All%d_SpikeScout_C.mat', nPatients);
    if cv5to50 || paired5to50
        name = sprintf('Step14m_Pooled_Transient_All%d_bp5_50_noNotch_SpikeScout_C.mat', nPatients);
    elseif withBackground
        name = sprintf('Step14m_Pooled_Transient_All%d_MR3PlusReviewedBackground_bp1_70_SpikeScout_C.mat', nPatients);
    end
    modelFile = fullfile(fileparts(datasetFile), 'model_outputs_normalizationC', name);
end
modelFile = char(modelFile);
[outDir, stem, ext] = fileparts(modelFile);
if isempty(outDir), outDir = pwd; end
assert(strcmpi(ext, '.mat') && ~isfile(modelFile) && ~isfolder(modelFile), ...
    'Choose a fresh .mat model output path: %s', modelFile);
if ~isfolder(outDir), mkdir(outDir); end
[ok, outputFolder] = fileattrib(outDir);
assert(ok && isscalar(outputFolder), 'Could not resolve the output folder: %s', outDir);
outDir = outputFolder.Name;
modelFile = fullfile(outDir, [stem ext]);

% Resolve input paths before temporarily switching to the CV code folder.
[okData, dataInfo] = fileattrib(datasetFile);
[okTemplate, templateInfo] = fileattrib(settings.architectureModelFile);
assert(okData && okTemplate && isscalar(dataInfo) && isscalar(templateInfo), ...
    'Could not resolve the source dataset and architecture template.');
datasetFile = dataInfo.Name;
architectureModelFile = templateInfo.Name;
if nargin < 3, cvCodeDir = []; end
restoreCodeDir = enter_cv_code(cvCodeDir, fileparts(mfilename('fullpath')));

stageData = [tempname(outDir) '_epochs.mat'];
stageModel = [tempname(outDir) '_model.mat'];
cleanup = onCleanup(@() delete_staging(stageData, stageModel)); %#ok<NASGU>
fprintf('Final refit: %d patients | %d windows | %d marked transients | %d reference negatives.\n', ...
    nPatients, nWindows, nTransient, nNegative);
if paired5to50
    fprintf('Training the paired 5-50 Hz data for %d epochs transferred from the 1-70 Hz patient CV.\n', epochs);
elseif withBackground
    fprintf('Training for %d epochs with the MR3 recipe and %d added reviewed background windows.\n', ...
        epochs, nBackground);
else
    fprintf('Training %g-%g Hz data for %d epochs, the median selected in its five patient CV folds.\n', ...
        prep.bpFreq(1), prep.bpFreq(2), epochs);
end
Step14i_Write_Pooled_Transient_Fold(datasetFile, stageData, ledger, ...
    true(nWindows,1), [], []);

opts = struct('reviewerDatasetFile', stageData, 'outModel', stageModel, ...
    'architectureModelFile', architectureModelFile, ...
    'numEpochs', epochs, 'miniBatchSize', settings.miniBatchSize, ...
    'learnRate', settings.learnRate, 'rngSeed', settings.rngSeed, ...
    'polarityRngSeed', settings.rngSeed + 1, ...
    'usePolarityAugmentation', settings.usePolarityAugmentation, ...
    'polarityFlipProbability', settings.polarityFlipProbability, ...
    'earlyStoppingPatience', Inf, 'fixedEpochTraining', true, ...
    'evaluateHeldOutTest', false, 'evaluateTestDuringTraining', false, ...
    'useReplay', false, 'balanceReviewerTrainClasses', true, ...
    'reviewerSpikeWeight', 1, 'reviewerNoSpikeWeight', 1, ...
    'applySoftmaxToOutput', false, 'loadReviewerTrainToMemory', true);
trained = Step12e_Train_Reviewer_Supervised_CNN_FromScratch(opts);
clear restoreCodeDir
assert(trained.bestEpoch == epochs && trained.checkpointInfo.completedEpochs == epochs && ...
    ~trained.checkpointInfo.testEvaluatedAfterTraining && isfinite(trained.trainLoss), ...
    'The trainer did not complete the requested final refit.');

% Check the same input layout and class dimension expected by SpikeScout.
checkpoint = load(stageModel, 'bestNet','pVal','pTest');
assert(isempty(checkpoint.pVal) && isempty(checkpoint.pTest), ...
    'The all-patient refit must not contain validation or test scores.');
net = dlupdate(@gather, checkpoint.bestNet);
state = net.State;
for k = 1:height(state)
    state.Value{k} = gather(state.Value{k});
end
net.State = state;
examples = matfile(stageData);
X = examples.X_train(1:3,1:meta.Cmodel,1:meta.Tmodel);
scores = predict(net, dlarray(permute(single(X), [2 3 1]), 'CTB'));
assert(isa(net.Layers(1), 'nnet.cnn.layer.SequenceInputLayer') && ...
    isequal(size(scores), [2 3]) && finddim(scores, 'C') == 1, ...
    'Expected one two-class score vector per training window.');
p = extractdata(scores);
assert(all(isfinite(p(:)) & p(:) >= 0 & p(:) <= 1) && all(abs(sum(p,1)-1) < 1e-4), ...
    'The final checkpoint did not return valid two-class probabilities.');
clear examples X net checkpoint

normalizationC = meta.normalizationC;
spikeScoutMeta = struct('normalization', normalizationC, ...
    'preprocessSpec', meta.preprocessSpec, 'chanLabels', {meta.chanLabels}, ...
    'FsModel', meta.FsModel, 'Cmodel', meta.Cmodel, 'Tmodel', meta.Tmodel, ...
    'windowSec', meta.buildInfo.windowSec, 'classOrder', [0 1], ...
    'sourceDatasetFile', datasetFile, 'requiredPredictor', 'SpikeScout_Predict_Run_C');
finalTrainingInfo = struct('Version','pooled_patient_cv_final_refit_v1', ...
    'SourceDatasetFile',datasetFile, 'DatasetStamp',trainingDatasetStamp, ...
    'TemplateStamp',spec.TemplateStamp, 'PatientCVPlan',char(planFile), ...
    'PatientCVResults',char(resultsFile), 'PatientCVTrainingEpochs',F.TrainingEpochs, ...
    'Epochs',epochs, 'Patients',nPatients, 'Windows',nWindows, ...
    'MarkedTransient',nTransient, 'ReferenceNegative',nNegative, ...
    'EpochSelection',durationSource, 'PatientCVSourceDatasetFile',patientCVDataset, ...
    'PatientCVSourceDatasetStamp',spec.DatasetStamp);
if withBackground
    finalTrainingInfo.ReviewedBackgroundWindows = nBackground;
end
save(stageModel, 'normalizationC','spikeScoutMeta','finalTrainingInfo', '-append');

% Publish the complete bundle without overwriting an existing checkpoint.
source = java.io.File(stageModel);
destination = java.io.File(modelFile);
javaMethod('move', 'java.nio.file.Files', source.toPath(), destination.toPath(), ...
    javaArray('java.nio.file.CopyOption', 0));
fprintf('\nSelect this model in SpikeScout (DL, %g-%g Hz):\n%s\n', ...
    meta.preprocessSpec.bpFreq(1), meta.preprocessSpec.bpFreq(2), modelFile);
end

function [meta, ledger, nBackground] = read_background_dataset(datasetFile, referenceFile, ledger, referenceMeta)
assert(isfile(datasetFile), 'Reviewed-background dataset not found: %s', datasetFile);
fields = {'normalizationC','preprocessSpec','buildInfo','chanLabels','FsModel','Cmodel','Tmodel'};
meta = load(datasetFile, fields{:});
assert(all(isfield(meta,fields)) && meta.buildInfo.complete && ...
    isfield(meta.buildInfo,'clinicalBackgroundAddition') && ...
    strcmp(meta.buildInfo.clinicalBackgroundAddition.Version,'reviewed_clinical_background_C_v1') && ...
    isfield(meta.buildInfo,'clinicalNoSpikeAddition') && ...
    isequaln(meta.buildInfo.clinicalNoSpikeAddition,referenceMeta.buildInfo.clinicalNoSpikeAddition) && ...
    isequaln(meta.preprocessSpec,referenceMeta.preprocessSpec) && ...
    isequaln(meta.normalizationC,referenceMeta.normalizationC) && ...
    isequaln(meta.chanLabels,referenceMeta.chanLabels) && ...
    isequal([meta.FsModel meta.Cmodel meta.Tmodel],[200 306 151]) && ...
    isequal(meta.buildInfo.windowSec,referenceMeta.buildInfo.windowSec), ...
    'Use the completed Step13q background append of the same 1-70 Hz MR3 dataset.');

nBackground = meta.buildInfo.clinicalBackgroundAddition.nAdded;
validateattributes(nBackground,{'numeric'},{'scalar','integer','positive','finite'});
baseline = matfile(referenceFile);
expanded = matfile(datasetFile);
roles = {'train','val','test'};
for k = 1:numel(roles)
    role = roles{k};
    labelName = ['y_' role];
    subjectName = ['subject_id_' role];
    uidName = ['event_uid_' role];
    xName = ['X_' role];
    D = load(datasetFile,labelName,subjectName,uidName);
    expected = sortrows(ledger(ledger.SourceSplit==k,:),'SourceRow');
    label = double(D.(labelName)(:));
    subject = canonical_subject(D.(subjectName));
    uid = string(D.(uidName)(:));
    nOriginal = height(expected);
    prefix = (1:nOriginal)';
    n = nOriginal + nBackground*(k==1);
    assert(numel(label)==n && numel(subject)==n && numel(uid)==n && ...
        isequal(expected.SourceRow,prefix) && isequal(expected.EventUID,uid(prefix)) && ...
        isequal(double(expected.Label),label(prefix)) && isequal(expected.Subject,subject(prefix)) && ...
        isequal(size(expanded,xName),[n 306 151]), ...
        'The original MR3 rows differ or there are unexpected additions in X_%s.',role);
    for first = 1:128:nOriginal
        rows = first:min(first+127,nOriginal);
        before = baseline.(xName)(rows,1:306,1:151);
        after = expanded.(xName)(rows,1:306,1:151);
        assert(isequaln(before,after), ...
            'Original MR3 waveforms differ in X_%s, rows %d through %d.',role,rows(1),rows(end));
    end
    if k==1
        extra = make_background_ledger(datasetFile,ledger,nOriginal,label,subject,uid);
    end
end
ledger = [ledger; extra(:,ledger.Properties.VariableNames)];
fprintf('Verified %d unchanged MR3-cohort windows and %d reviewed additions.\n', ...
    height(ledger)-nBackground,nBackground);
end

function extra = make_background_ledger(datasetFile, ledger, nOriginal, label, subject, uid)
S = load(datasetFile,'ClinicalBackgroundEpochs','training_source');
rows = (nOriginal+1:numel(label))';
B = S.ClinicalBackgroundEpochs;
fields = {'Keep','output_array_row','EventUID','Subject','Source','Label','ReviewLabel','Reviewer'};
assert(istable(B) && all(ismember(fields,B.Properties.VariableNames)) && ...
    all(ismember(B.Keep,[0 1])), 'Missing reviewed-background provenance.');
B = sortrows(B(logical(B.Keep),:),'output_array_row');
reviewer = strtrim(string(B.Reviewer));
source = string(S.training_source(:));
assert(numel(source)==numel(label) && all(label(rows)==0) && ...
    all(source(rows)=="clinical_reviewer_confirmed_no_spike") && ...
    isequal(double(B.output_array_row),rows) && isequal(string(B.EventUID),uid(rows)) && ...
    isequal(canonical_subject(B.Subject),subject(rows)) && all(B.Label==0) && ...
    all(string(B.Source)=="ordinary_background" & string(B.ReviewLabel)=="no_spike") && ...
    all(~ismissing(reviewer) & strlength(reviewer)>0) && ...
    numel(unique(uid(rows)))==numel(rows) && ~any(ismember(uid(rows),ledger.EventUID)), ...
    'Every added row must be a distinct ordinary-background window approved by a named reviewer.');
[found,mapped] = ismember(subject(rows),ledger.Subject);
assert(all(found), 'Background windows must belong to patients already present in the MR3 cohort.');
extra = table(ones(numel(rows),1),rows,subject(rows),label(rows),uid(rows),ledger.Fold(mapped), ...
    'VariableNames',{'SourceSplit','SourceRow','Subject','Label','EventUID','Fold'});
end

function subject = canonical_subject(value)
subject = string(value);
subject = regexprep(lower(strtrim(subject(:))), '_run_?\d+.*$', '');
subject = regexprep(subject, '[^a-z0-9]', '');
end

function meta = read_paired_dataset(datasetFile, ledger, referenceMeta)
assert(isfile(datasetFile), 'Paired 5-50 Hz dataset not found: %s', datasetFile);
fields = {'normalizationC','preprocessSpec','buildInfo','chanLabels','FsModel','Cmodel','Tmodel'};
meta = load(datasetFile, fields{:});
assert(all(isfield(meta,fields)) && meta.buildInfo.complete && ...
    strcmp(meta.normalizationC.version, 'run_type_robust_v1') && ...
    isequal([meta.FsModel meta.Cmodel meta.Tmodel], [200 306 151]) && ...
    isequal(meta.buildInfo.windowSec, [-0.25 0.5]) && ...
    isequal(string(meta.chanLabels(:)),string(referenceMeta.chanLabels(:))) && ...
    meta.preprocessSpec.Fs == 200 && isequal(meta.preprocessSpec.bpFreq, [5 50]) && ...
    strcmp(meta.preprocessSpec.lineNoiseMethod, 'none') && ...
    isempty(meta.preprocessSpec.notchBandHz), ...
    'Select the completed paired 5-50 Hz dataset with Normalization C and no notch.');
assert(isfield(meta.buildInfo,'pairedBandpass') && ...
    meta.buildInfo.pairedBandpass.keptAllReferenceRows, ...
    'Expected the completed paired rebuild with all original event rows retained.');

source = matfile(datasetFile);
roles = {'train','val','test'};
for k = 1:numel(roles)
    labelName = ['y_' roles{k}];
    subjectName = ['subject_id_' roles{k}];
    uidName = ['event_uid_' roles{k}];
    D = load(datasetFile, labelName, subjectName, uidName);
    expected = sortrows(ledger(ledger.SourceSplit == k,:), 'SourceRow');
    assert(all(isfield(D,{labelName,subjectName,uidName})), ...
        'The paired %s split has no complete event metadata.', roles{k});
    subject = regexprep(lower(strtrim(string(D.(subjectName)(:)))), '_run_?\d+.*$', '');
    subject = regexprep(subject, '[^a-z0-9]', '');
    assert(isequal(expected.SourceRow, (1:height(expected))') && ...
        isequal(expected.EventUID,string(D.(uidName)(:))) && ...
        isequal(double(expected.Label),double(D.(labelName)(:))) && ...
        isequal(expected.Subject,subject) && ...
        isequal(size(source,['X_' roles{k}]),[height(expected),306,151]), ...
        ['The paired %s split differs from patient CV in IDs, labels, subjects, rows, or ' ...
         'waveform dimensions. Select the paired dataset with the original cohort.'], roles{k});
end
end

function restoreDir = enter_cv_code(codeDir, runnerDir)
trainerFile = 'Step12e_Train_Reviewer_Supervised_CNN_FromScratch.m';
writerFile = 'Step14i_Write_Pooled_Transient_Fold.m';
if isempty(codeDir)
    codeDir = runnerDir;
    if ~isfile(fullfile(codeDir, trainerFile)) || ~isfile(fullfile(codeDir, writerFile))
        codeDir = fileparts(which(writerFile));
    end
end
codeDir = char(codeDir);
assert(~isempty(codeDir) && isfolder(codeDir) && ...
    isfile(fullfile(codeDir, trainerFile)) && isfile(fullfile(codeDir, writerFile)), ...
    ['Supply the Pooled_Transient_CV folder as the third input. It must contain ' ...
     '%s and %s.'], trainerFile, writerFile);
previousDir = pwd;
restoreDir = onCleanup(@() cd(previousDir));
cd(codeDir);
trainer = fullfile(pwd, trainerFile);
writer = fullfile(pwd, writerFile);
assert(strcmp(which(trainerFile), trainer) && strcmp(which(writerFile), writer), ...
    'MATLAB resolved a different CV trainer or fold writer.');
source = fileread(trainer);
assert(contains(source, 'fixedEpochTraining') && contains(source, 'evaluateHeldOutTest'), ...
    'The trainer in %s does not support the fixed-epoch refit. Use the CV trainer.', pwd);
end

function stamp = file_stamp(path)
assert(isfile(path), 'File not found: %s', path);
info = dir(path);
stamp = [info.bytes, info.datenum];
end

function delete_staging(varargin)
for k = 1:nargin
    if isfile(varargin{k}), delete(varargin{k}); end
end
end
