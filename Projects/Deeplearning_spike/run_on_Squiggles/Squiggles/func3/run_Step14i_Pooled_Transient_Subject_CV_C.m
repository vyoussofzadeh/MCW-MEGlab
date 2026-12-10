function R = run_Step14i_Pooled_Transient_Subject_CV_C(datasetFile, outDir, folds, in, splitUnit)
% Pool all original splits and rotate every patient through one outer test fold.
%   R = run_Step14i_Pooled_Transient_Subject_CV_C;             % preview only
%   R = run_Step14i_Pooled_Transient_Subject_CV_C([],[],1);    % one outer fold
%   R = run_Step14i_Pooled_Transient_Subject_CV_C([],[],1:5);  % run/resume all
% Tune duration on a patient group inside the outer training partition, then
% initialize a fresh network and fit all four training groups for that duration.
% Labels are the existing expert-marked and reference-negative window labels.
% Pass in.referenceCVDir to reuse an original patient CV plan, adding MR3
% reference-negative windows only to the eligible training partitions.

root = '/data/MEG/Research/SpikeDetection/DL_model';
if nargin < 5 || isempty(splitUnit), splitUnit = "patient"; end
splitUnit = string(splitUnit);
assert(isscalar(splitUnit) && any(splitUnit == ["patient","event"]), ...
    'Split unit must be patient or event.');
byEvent = splitUnit == "event";
if nargin < 1 || isempty(datasetFile)
    datasetFile = fullfile(root, 'dataset_ManojPlusClinical_bp1_70_notch59_61_20261103_155918.mat');
end
datasetFile = char(datasetFile);
if nargin < 4 || isempty(in), in = struct(); end
matched = isfield(in, 'referenceCVDir');
if nargin < 2 || isempty(outDir)
    outputName = 'cv_Pooled_Transient_4Train_1Test';
    if byEvent, outputName = 'cv_Pooled_Transient_Event_4Train_1Test'; end
    if matched
        [~, stem] = fileparts(datasetFile);
        outputName = [stem '_MatchedSubjectCV'];
    end
    outDir = fullfile(fileparts(datasetFile), outputName);
end
outDir = char(outDir);
if nargin < 3, folds = []; end
K = 5;
if matched
    assert(~byEvent && isscalar(fieldnames(in)), ...
        'Matched MR3 CV uses patient folds and reuses the baseline training settings.');
    reference = read_reference_cv(in.referenceCVDir, K);
    in = reference.Spec.Settings;
end
assert(isnumeric(folds) && all(ismember(folds(:), 1:K)) && ...
    numel(unique(folds)) == numel(folds), 'Select distinct folds from 1 to 5.');

settings = struct('architectureModelFile', fullfile(root, ...
    'Step5_lowmem_CNN1D_bp5_50_m250_p500_20260604_134703.mat'), ...
    'maxTuningEpochs', 40, 'earlyStoppingPatience', 6, 'miniBatchSize', 32, ...
    'learnRate', 1e-4, 'foldSeed', 20261029, 'rngSeed', 20261029, ...
    'usePolarityAugmentation', true, 'polarityFlipProbability', 0.5);
names = fieldnames(in);
for k = 1:numel(names)
    assert(isfield(settings, names{k}), 'Unknown option: %s', names{k});
    settings.(names{k}) = in.(names{k});
end
settings.architectureModelFile = char(settings.architectureModelFile);
validateattributes(settings.maxTuningEpochs, {'numeric'}, {'scalar','integer','positive','finite'});
validateattributes(settings.miniBatchSize, {'numeric'}, {'scalar','integer','positive','finite'});
validateattributes(settings.learnRate, {'numeric'}, {'scalar','positive','finite'});
validateattributes(settings.rngSeed, {'numeric'}, {'scalar','integer','>=',0,'<=',2^32-K-2});

assert(isfile(datasetFile), 'Pooled dataset not found: %s', datasetFile);
[ledger, meta] = read_pooled_ledger(datasetFile);
[patients, ~, patientRow] = unique(ledger.Subject);
nMarked = accumarray(patientRow, ledger.Label);
nNegative = accumarray(patientRow, 1 - ledger.Label);
evaluate = true(height(ledger), 1);
if byEvent
    ledger.EventGroup = Step14j_Group_Transient_Events(datasetFile, ledger, ...
        meta.FsModel, meta.buildInfo.windowSec);
    [groups, ~, groupRow] = unique(ledger.EventGroup);
    groupMarked = accumarray(groupRow, ledger.Label);
    groupNegative = accumarray(groupRow, 1 - ledger.Label);
    groupWindows = groupMarked + groupNegative;
    groupFold = Step14i_Assign_Pooled_Transient_Folds([groupMarked groupNegative], K, settings.foldSeed);
    ledger.Fold = groupFold(groupRow);
    patientTestFolds = sum(accumarray([patientRow ledger.Fold], 1, [numel(patients) K]) > 0, 2);
    subjectPlan = table(patients, nMarked, nNegative, patientTestFolds, ...
        'VariableNames', {'Subject','MarkedTransient','ReferenceNegative','TestFolds'});
else
    if matched
        [patientFold, evaluate] = match_reference_rows(datasetFile, meta, ledger, patients, reference);
    else
        patientFold = Step14i_Assign_Pooled_Transient_Folds([nMarked nNegative], K, settings.foldSeed);
    end
    ledger.Fold = patientFold(patientRow);
    subjectPlan = table(patients, patientFold, nMarked, nNegative, ...
        'VariableNames', {'Subject','Fold','MarkedTransient','ReferenceNegative'});
end

R = struct();
R.DatasetFile = datasetFile;
R.OutDir = outDir;
R.Settings = settings;
R.Cohort = table(numel(patients), height(ledger), sum(nMarked), sum(nNegative), ...
    nnz(nMarked > 0 & nNegative > 0), nnz(nMarked > 0 & nNegative == 0), ...
    nnz(nMarked == 0 & nNegative > 0), 'VariableNames', ...
    {'Patients','Windows','MarkedTransient','ReferenceNegative','BothClassesPatients', ...
    'MarkedOnlyPatients','ReferenceNegativeOnlyPatients'});
R.SubjectPlan = subjectPlan;
if matched
    R.ReferenceCVDir = reference.Folder;
    R.MatchedWindows = nnz(evaluate);
    R.AddedTrainingOnlyWindows = nnz(~evaluate);
    fprintf('Matched patient CV: %d original evaluation windows | %d training-only MR3 windows.\n', ...
        R.MatchedWindows, R.AddedTrainingOnlyWindows);
end
if byEvent
    R.SplitUnit = splitUnit;
    R.EventCohort = table(numel(groups), nnz(groupWindows > 1), max(groupWindows), ...
        'VariableNames', {'EventGroups','MultiWindowGroups','LargestGroupWindows'});
    R.EventGroupPlan = table(groups, groupFold, groupMarked, groupNegative, ...
        'VariableNames', {'EventGroup','Fold','MarkedTransient','ReferenceNegative'});
    sharedPatients = zeros(K, 1);
end
R.FoldPlan = table();
R.TuningPlan = table();
for f = 1:K
    test = ledger.Fold == f;
    validation = ledger.Fold == mod(f, K) + 1;
    if byEvent
        sharedPatients(f) = numel(intersect(ledger.Subject(test), ledger.Subject(~test)));
    end
    R.FoldPlan = [R.FoldPlan; count_split(ledger, f, "train", ~test, true); ...
        count_split(ledger, f, "test", test & evaluate, false)];
    R.TuningPlan = [R.TuningPlan; count_split(ledger, f, "tune_train", ~test & ~validation, true); ...
        count_split(ledger, f, "tune_validation", validation & evaluate, false)];
end
disp(R.Cohort)
disp(R.FoldPlan)
if byEvent
    R.PatientOverlap = table((1:K)', sharedPatients, ...
        'VariableNames', {'Fold','SharedTrainTestPatients'});
    disp(R.EventCohort)
    disp(R.PatientOverlap)
end
if isempty(folds), return; end

here = fileparts(mfilename('fullpath'));
trainer = which('Step12e_Train_Reviewer_Supervised_CNN_FromScratch');
assert(strcmp(trainer, fullfile(here, 'Step12e_Train_Reviewer_Supervised_CNN_FromScratch.m')) && ...
    contains(fileread(trainer), 'fixedEpochTraining'), ...
    'Run from the new CV folder so MATLAB uses the included Step12e trainer.');
assert(isfile(settings.architectureModelFile), 'Architecture template not found: %s', settings.architectureModelFile);
if ~isfolder(outDir), mkdir(outDir); end
lockPath = fullfile(outDir, '.pooled_cv_in_progress');
lock = javaObject('java.io.File', lockPath);
assert(lock.mkdir(), 'An analysis is already writing to this folder, or a prior lock remains: %s', lockPath);
releaseLock = onCleanup(@() rmdir(lockPath)); %#ok<NASGU>

version = 'pooled_4train_1test_v1';
if byEvent, version = 'pooled_eventgroup_4train_1test_v1'; end
if matched, version = 'pooled_patient_mr3_matched_v1'; end
spec = struct('Version', version, 'DatasetFile', datasetFile, ...
    'DatasetStamp', file_stamp(datasetFile), 'TemplateStamp', file_stamp(settings.architectureModelFile), ...
    'Settings', settings, 'Ledger', ledger);
if matched
    spec.ReferenceCVDir = reference.Folder;
    spec.ReferenceDatasetStamp = reference.Spec.DatasetStamp;
    spec.EvaluationRows = evaluate;
end
planFile = fullfile(outDir, 'analysis_plan.mat');
if isfile(planFile)
    prior = load(planFile, 'spec');
    assert(isfield(prior, 'spec') && isequaln(prior.spec, spec), ...
        'This output folder contains a different cohort or training recipe. Choose a new outDir.');
else
    existing = dir(fullfile(outDir, 'fold_*'));
    assert(isempty(existing), 'Existing fold outputs have no matching analysis plan. Choose a new outDir.');
    if matched
        verify_original_waveforms(reference.Spec.DatasetFile, datasetFile, reference.Spec.Ledger);
    end
    save_staged(planFile, struct('spec', spec, 'Cohort', R.Cohort, ...
        'FoldPlan', R.FoldPlan, 'TuningPlan', R.TuningPlan, 'SubjectPlan', subjectPlan));
end

for f = reshape(folds, 1, [])
    foldDir = fullfile(outDir, sprintf('fold_%02d', f));
    if ~isfolder(foldDir), mkdir(foldDir); end
    tuneFile = fullfile(foldDir, 'tuning_model.mat');
    finalFile = fullfile(foldDir, 'model.mat');
    test = ledger.Fold == f;
    validation = ledger.Fold == mod(f, K) + 1;
    testRows = test & evaluate;
    validationRows = validation & evaluate;
    trainOpts = make_training_options(settings, f);
    if ~isfile(tuneFile)
        fprintf('\nFold %d/%d. Selecting training duration within four training groups.\n', f, K);
        train_phase(datasetFile, tuneFile, ledger, ~test & ~validation, validationRows, ...
            false(height(ledger), 1), trainOpts, struct(), splitUnit);
    end
    selectedEpoch = read_tuned_epoch(tuneFile, nnz(validationRows), settings.maxTuningEpochs);

    if ~isfile(finalFile)
        fprintf('\nFold %d/%d. Fitting all four training groups for %d epochs.\n', f, K, selectedEpoch);
        trainOpts.fixedEpochTraining = true;
        trainOpts.evaluateHeldOutTest = true;
        trainOpts.numEpochs = selectedEpoch;
        trainOpts.earlyStoppingPatience = Inf;
        modelMeta = make_model_metadata(meta, datasetFile, f, selectedEpoch);
        if byEvent, modelMeta.analysisFold.SplitUnit = splitUnit; end
        train_phase(datasetFile, finalFile, ledger, ~test, false(height(ledger), 1), ...
            testRows, trainOpts, modelMeta, splitUnit);
    else
        fprintf('Fold %d/%d. Reusing completed model.\n', f, K);
    end
    R = collect_fold_results(R, ledger, K, evaluate);
    if matched
        R = compare_matched_results(R, reference.Results);
        writetable(R.MatchedFoldMetrics, fullfile(outDir, 'matched_fold_metrics.csv'));
    end
    save_staged(fullfile(outDir, 'analysis_results.mat'), struct('R', R));
    writetable(R.FoldPlan, fullfile(outDir, 'fold_counts.csv'));
    writetable(R.FoldMetrics, fullfile(outDir, 'fold_metrics.csv'));
end
disp(R.FoldMetrics)
disp(R.Aggregate)
if matched
    disp(R.MatchedFoldMetrics)
    disp(R.MatchedAggregate)
end
end

function reference = read_reference_cv(folder, K)
folder = char(folder);
planFile = fullfile(folder, 'analysis_plan.mat');
resultsFile = fullfile(folder, 'analysis_results.mat');
assert(~isempty(folder) && isfile(planFile) && isfile(resultsFile), ...
    'Supply the completed original patient CV directory.');
P = load(planFile, 'spec');
S = load(resultsFile, 'R');
spec = P.spec;
B = S.R;
identity = {'Subject','EventUID','Label','Fold'};
assert(strcmp(spec.Version, 'pooled_4train_1test_v1') && ...
    strcmp(spec.DatasetFile, B.DatasetFile) && isequaln(spec.Settings, B.Settings) && ...
    isequal(sort(B.FoldMetrics.Fold), (1:K)') && ...
    isequaln(B.OutOfFold(:,identity), spec.Ledger(:,identity)), ...
    'The reference must be a complete original patient CV run with aligned scores.');
validate_scores(B.OutOfFold.ModelP, height(spec.Ledger));
assert(isequal(file_stamp(spec.DatasetFile), spec.DatasetStamp) && ...
    isequal(file_stamp(spec.Settings.architectureModelFile), spec.TemplateStamp), ...
    'The original dataset and architecture template must match the reference plan.');
reference = struct('Folder', folder, 'Spec', spec, 'Results', B);
end

function [patientFold, evaluate] = match_reference_rows(datasetFile, meta, ledger, patients, reference)
B = reference.Spec.Ledger;
identity = {'SourceSplit','SourceRow','Subject','Label','EventUID'};
[found, originalRows] = ismember(B.EventUID, ledger.EventUID);
assert(all(found) && issorted(originalRows) && isequaln(ledger(originalRows,identity), B(:,identity)), ...
    'The expanded dataset must preserve every original window, label, subject, and source row.');
assignments = unique(B(:,{'Subject','Fold'}));
[found, row] = ismember(patients, assignments.Subject);
assert(all(found) && height(assignments) == numel(patients), ...
    'The expanded and reference plans must have the same patients with one fold each.');
patientFold = assignments.Fold(row);

evaluate = false(height(ledger), 1);
evaluate(originalRows) = true;
extra = ledger(~evaluate,:);
assert(~isempty(extra) && all(extra.SourceSplit == 1 & extra.Label == 0), ...
    'Expected added MR3 negatives in the expanded source training split.');
D = load(datasetFile, 'training_source');
assert(isfield(D, 'training_source') && numel(D.training_source) == nnz(ledger.SourceSplit == 1) && ...
    all(string(D.training_source(extra.SourceRow)) == "clinical_mr3_reference_unmatched"), ...
    'Every added window must have the clinical MR3 reference-negative source tag.');
originalMeta = load(reference.Spec.DatasetFile, 'preprocessSpec', 'normalizationC', 'chanLabels', 'buildInfo');
assert(isequaln(meta.preprocessSpec, originalMeta.preprocessSpec) && ...
    isequaln(meta.normalizationC, originalMeta.normalizationC) && ...
    isequaln(meta.chanLabels, originalMeta.chanLabels) && ...
    isequal(meta.buildInfo.windowSec, originalMeta.buildInfo.windowSec), ...
    'The expanded dataset must preserve the original preprocessing, normalization, channels, and window.');
end

function verify_original_waveforms(referenceFile, expandedFile, referenceLedger)
baseline = matfile(referenceFile);
expanded = matfile(expandedFile);
fields = {'X_train','X_val','X_test'};
block = 128;
for k = 1:numel(fields)
    name = fields{k};
    dims = size(baseline, name);
    assert(dims(1) == nnz(referenceLedger.SourceSplit == k), ...
        'Unexpected waveform dimensions in the reference %s.', name);
    for start = 1:block:dims(1)
        rows = start:min(start + block - 1, dims(1));
        original = baseline.(name)(rows,1:dims(2),1:dims(3));
        updated = expanded.(name)(rows,1:dims(2),1:dims(3));
        assert(isequaln(original, updated), ...
            'Expanded dataset differs from the original waveforms in %s, rows %d to %d.', ...
            name, rows(1), rows(end));
    end
end
fprintf('Verified exact waveform equality for all original windows.\n');
end

function R = compare_matched_results(R, B)
M = R.FoldMetrics;
[found, baselineRows] = ismember(M.Fold, B.FoldMetrics.Fold);
identity = {'Subject','EventUID','Label','Fold'};
baselineWindows = ismember(B.OutOfFold.Fold, M.Fold);
assert(all(found) && isequaln(R.OutOfFold(:,identity), B.OutOfFold(baselineWindows,identity)), ...
    'Paired scores must cover the same held-out events in the same order.');
F = B.FoldMetrics(baselineRows,:);
R.MatchedFoldMetrics = table(M.Fold, M.TestPatients, M.TestWindows, ...
    F.TrainingEpochs, M.TrainingEpochs, F.AveragePrecision, M.AveragePrecision, ...
    M.AveragePrecision - F.AveragePrecision, F.AUROC, M.AUROC, M.AUROC - F.AUROC, ...
    'VariableNames', {'Fold','TestPatients','TestWindows','BaselineEpochs','MR3Epochs', ...
    'BaselineAP','MR3AP','DeltaAP','BaselineAUROC','MR3AUROC','DeltaAUROC'});
R.MatchedAggregate = table(height(M), sum(M.TestPatients), sum(M.TestWindows), ...
    mean(F.AveragePrecision), mean(M.AveragePrecision), mean(M.AveragePrecision - F.AveragePrecision), ...
    mean(F.AUROC), mean(M.AUROC), mean(M.AUROC - F.AUROC), 'VariableNames', ...
    {'FoldsScored','TestPatients','TestWindows','BaselineMeanAP','MR3MeanAP','MeanDeltaAP', ...
    'BaselineMeanAUROC','MR3MeanAUROC','MeanDeltaAUROC'});
end

function [ledger, meta] = read_pooled_ledger(datasetFile)
splits = {'train','val','test'};
fields = {'normalizationC','preprocessSpec','buildInfo','chanLabels','FsModel','Cmodel','Tmodel'};
meta = load(datasetFile, fields{:});
assert(all(isfield(meta, fields)) && meta.buildInfo.complete && ...
    strcmp(meta.normalizationC.version, 'run_type_robust_v1') && ...
    isequal([meta.FsModel meta.Cmodel meta.Tmodel], [200 306 151]), ...
    'Expected a completed Normalization C dataset with 306 channels and 151 samples at 200 Hz.');
source = matfile(datasetFile);
parts = cell(numel(splits), 1);
for k = 1:numel(splits)
    role = splits{k};
    yName = ['y_' role];
    subjectName = ['subject_id_' role];
    uidName = ['event_uid_' role];
    row = load(datasetFile, yName, subjectName, uidName);
    assert(all(isfield(row, {yName, subjectName, uidName})), 'Missing %s metadata.', role);
    label = double(row.(yName)(:));
    subject = regexprep(lower(strtrim(string(row.(subjectName)(:)))), '_run_?\d+.*$', '');
    subject = regexprep(subject, '[^a-z0-9]', '');
    uid = string(row.(uidName)(:));
    n = numel(label);
    assert(n > 0 && numel(subject) == n && numel(uid) == n && ...
        all(ismember(label, [0 1])) && all(~ismissing(subject) & strlength(subject) > 0) && ...
        all(~ismissing(uid) & strlength(uid) > 0) && ...
        isequal(size(source, ['X_' role]), [n meta.Cmodel meta.Tmodel]), ...
        'Invalid labels, patient IDs, event IDs or waveform dimensions in %s.', role);
    parts{k} = table(repmat(k,n,1), (1:n)', subject, label, uid, ...
        'VariableNames', {'SourceSplit','SourceRow','Subject','Label','EventUID'});
end
ledger = vertcat(parts{:});
assert(numel(unique(ledger.EventUID)) == height(ledger), 'The pooled dataset contains duplicate event IDs.');
end

function S = count_split(ledger, f, role, take, balance)
nMarked = nnz(ledger.Label(take) == 1);
nNegative = nnz(ledger.Label(take) == 0);
assert(nMarked > 0 && nNegative > 0, 'Fold %d %s needs windows from both classes.', f, char(role));
ids = ledger.Subject(take);
markedSubjects = unique(ids(ledger.Label(take) == 1));
negativeSubjects = unique(ids(ledger.Label(take) == 0));
draws = NaN;
if balance, draws = max(nMarked, nNegative); end
S = table(f, role, numel(unique(ids)), nnz(take), nMarked, nNegative, ...
    numel(setdiff(markedSubjects, negativeSubjects)), numel(setdiff(negativeSubjects, markedSubjects)), ...
    draws, 'VariableNames', {'Fold','Split','Patients','Windows','MarkedTransient','ReferenceNegative', ...
    'MarkedOnlyPatients','ReferenceNegativeOnlyPatients','TrainingDrawsPerClass'});
if ismember('EventGroup', ledger.Properties.VariableNames)
    S.EventGroups = numel(unique(ledger.EventGroup(take)));
end
end

function opts = make_training_options(settings, f)
opts = struct('architectureModelFile', settings.architectureModelFile, ...
    'numEpochs', settings.maxTuningEpochs, 'miniBatchSize', settings.miniBatchSize, ...
    'learnRate', settings.learnRate, 'rngSeed', settings.rngSeed + f, ...
    'polarityRngSeed', settings.rngSeed + f + 1, ...
    'usePolarityAugmentation', settings.usePolarityAugmentation, ...
    'polarityFlipProbability', settings.polarityFlipProbability, ...
    'earlyStoppingPatience', settings.earlyStoppingPatience, ...
    'fixedEpochTraining', false, 'evaluateHeldOutTest', false, ...
    'evaluateTestDuringTraining', false, 'useReplay', false, ...
    'balanceReviewerTrainClasses', true, 'reviewerSpikeWeight', 1, ...
    'reviewerNoSpikeWeight', 1, 'bestMetric', 'valloss', 'maxAllowedValAccDrop', Inf, ...
    'applySoftmaxToOutput', false, 'loadReviewerTrainToMemory', true);
end

function train_phase(datasetFile, modelFile, ledger, train, val, test, opts, metadata, splitUnit)
folder = fileparts(modelFile);
stageData = [tempname(folder) '_epochs.mat'];
stageModel = [tempname(folder) '_model.mat'];
cleanup = onCleanup(@() delete_temporary(stageData, stageModel)); %#ok<NASGU>
if splitUnit == "event"
    Step14i_Write_Pooled_Transient_Fold(datasetFile, stageData, ledger, train, val, test, splitUnit);
else
    Step14i_Write_Pooled_Transient_Fold(datasetFile, stageData, ledger, train, val, test);
end
opts.reviewerDatasetFile = stageData;
opts.outModel = stageModel;
result = Step12e_Train_Reviewer_Supervised_CNN_FromScratch(opts);
assert(isfile(stageModel) && result.bestEpoch >= 1, 'Training did not save a trained checkpoint.');
if opts.fixedEpochTraining
    assert(result.bestEpoch == opts.numEpochs, 'The refit stopped before its selected duration.');
    checkpoint = load(stageModel, 'pTest');
    validate_scores(checkpoint.pTest, nnz(test));
    save(stageModel, '-struct', 'metadata', '-append');
else
    read_tuned_epoch(stageModel, nnz(val), opts.numEpochs);
end
assert(~isfile(modelFile), 'A model already exists at %s.', modelFile);
[ok, message] = movefile(stageModel, modelFile);
assert(ok, 'Could not finalize checkpoint: %s', message);
end

function epoch = read_tuned_epoch(modelFile, validationCount, maxEpochs)
M = load(modelFile, 'bestEpoch','valLoss','pVal','pTest','opts');
assert(all(isfield(M, {'bestEpoch','valLoss','pVal','pTest','opts'})) && ...
    M.bestEpoch >= 1 && M.bestEpoch <= maxEpochs && isfinite(M.valLoss) && ...
    ~M.opts.fixedEpochTraining && ~M.opts.evaluateHeldOutTest && isempty(M.pTest), ...
    'Invalid training-only tuning checkpoint: %s', modelFile);
validate_scores(M.pVal, validationCount);
epoch = M.bestEpoch;
end

function metadata = make_model_metadata(meta, datasetFile, fold, epochs)
normalizationC = meta.normalizationC;
spikeScoutMeta = struct('normalization', normalizationC, ...
    'preprocessSpec', meta.preprocessSpec, 'chanLabels', {meta.chanLabels}, ...
    'FsModel', meta.FsModel, 'Cmodel', meta.Cmodel, 'Tmodel', meta.Tmodel, ...
    'windowSec', meta.buildInfo.windowSec, 'classOrder', [0 1], ...
    'sourceDatasetFile', datasetFile, 'requiredPredictor', 'SpikeScout_Predict_Run_C');
analysisFold = struct('Fold', fold, 'RefitEpochs', epochs);
metadata = struct('normalizationC', normalizationC, 'spikeScoutMeta', spikeScoutMeta, ...
    'analysisFold', analysisFold);
end

function R = collect_fold_results(R, ledger, K, evaluate)
scores = nan(height(ledger), 1);
metrics = table();
for f = 1:K
    modelFile = fullfile(R.OutDir, sprintf('fold_%02d', f), 'model.mat');
    if ~isfile(modelFile), continue; end
    take = ledger.Fold == f & evaluate;
    M = load(modelFile, 'pTest','bestEpoch','opts','analysisFold');
    assert(all(isfield(M, {'pTest','bestEpoch','opts','analysisFold'})) && ...
        M.opts.fixedEpochTraining && M.opts.evaluateHeldOutTest && ...
        ~M.opts.evaluateTestDuringTraining && M.analysisFold.Fold == f && ...
        M.bestEpoch == M.analysisFold.RefitEpochs && M.bestEpoch == M.opts.numEpochs, ...
        'Invalid held-out checkpoint: %s', modelFile);
    if isfield(R, 'SplitUnit')
        assert(isfield(M.analysisFold, 'SplitUnit') && M.analysisFold.SplitUnit == R.SplitUnit, ...
            'Checkpoint split unit does not match this analysis: %s', modelFile);
    end
    p = validate_scores(M.pTest, nnz(take));
    scores(take) = p;
    y = ledger.Label(take);
    [ap, auc] = ranking_metrics(y, p);
    counts = R.FoldPlan(R.FoldPlan.Fold == f & R.FoldPlan.Split == "test", :);
    row = table(f, M.bestEpoch, counts.Patients, counts.Windows, counts.MarkedTransient, ...
        counts.ReferenceNegative, mean(y), ap, auc, 'VariableNames', ...
        {'Fold','TrainingEpochs','TestPatients','TestWindows','MarkedTransient', ...
        'ReferenceNegative','TestPrevalence','AveragePrecision','AUROC'});
    metrics = [metrics; row];
end
R.FoldMetrics = metrics;
scored = isfinite(scores);
R.OutOfFold = ledger(scored, {'Subject','EventUID','Label','Fold'});
if ismember('EventGroup', ledger.Properties.VariableNames)
    R.OutOfFold.EventGroup = ledger.EventGroup(scored);
end
R.OutOfFold.ModelP = scores(scored);
sd = NaN;
if height(metrics) > 1, sd = std(metrics.AveragePrecision); end
R.Aggregate = table(height(metrics), K, numel(unique(R.OutOfFold.Subject)), height(R.OutOfFold), ...
    mean(metrics.AveragePrecision), sd, mean(metrics.AUROC), 'VariableNames', ...
    {'FoldsScored','TotalFolds','TestPatients','TestWindows','MeanFoldAP','SDFoldAP','MeanFoldAUROC'});
end

function p = validate_scores(values, expected)
p = double(values(:));
assert(numel(p) == expected && all(isfinite(p) & p >= 0 & p <= 1), ...
    'The model scores do not match the expected evaluation windows.');
end

function [ap, auc] = ranking_metrics(y, p)
[score, order] = sort(p, 'descend');
last = [find(diff(score) ~= 0); numel(score)];
truePositive = cumsum(y(order) == 1);
truePositive = truePositive(last);
recall = truePositive / nnz(y == 1);
precision = truePositive ./ last;
falsePositiveRate = (last - truePositive) / nnz(y == 0);
ap = sum(precision .* diff([0; recall]));
auc = trapz([0; falsePositiveRate], [0; recall]);
end

function stamp = file_stamp(path)
info = dir(path);
stamp = [info.bytes info.datenum];
end

function save_staged(path, contents)
stage = [tempname(fileparts(path)) '.mat'];
cleanup = onCleanup(@() delete_temporary(stage)); %#ok<NASGU>
save(stage, '-struct', 'contents', '-v7.3');
[ok, message] = movefile(stage, path, 'f');
assert(ok, 'Could not save %s: %s', path, message);
end

function delete_temporary(varargin)
for k = 1:nargin
    if isfile(varargin{k}), delete(varargin{k}); end
end
end
