%% ------------------------------------------------------------------------
% Step12a_Build_Reviewer_Supervised_DL_Dataset.m
%
% Build a model-ready reviewer-supervised train/val/test dataset from reviewer-final event
% files. The output mirrors the training dataset geometry used by SpikeScout:
%   X_train / X_val / X_test: N x channels x time
%   y_*: N x 1, where 1=reviewer-final spike event and 0=random background
%
% The data are bandpass filtered, cropped, and normalized using the original
% training dataset mu/sig, not recomputed from the validation data.
% -------------------------------------------------------------------------

clc; clear;

%% ======================== USER SETTINGS =================================

opts.ftRoot = '/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022';

% Reviewer-final spike event files.
opts.referenceEveDirs = {
    '/MEG_data/AHW_SpikeAnalysis/Reviewer/data/sss'
    };
opts.referenceEvePattern = '*_spk_DS.eve';

% Reviewer annot files are the evidence that the reviewer reviewed the run.
% Spike event files are only used when a matching reviewer/base annot exists
% if requireAnnotForSpikeEvents is true.
opts.reviewAnnotDirs = {
    '/MEG_data/AHW_SpikeAnalysis/Reviewer/data/sss'
    };
opts.reviewAnnotPattern = '*-annot.fif';
opts.requireAnnotForSpikeEvents = true;

% Search roots for matching raw FIF files.
opts.rawSearchDirs = {
    '/MEG_data/AHW_SpikeAnalysis/Reviewer/data/sss'
    '/MEG_data/AHW_SpikeAnalysis/MEG_data/sss'
    '/MEG_data/AHW_SpikeAnalysis/MEG_data'
    '/MEG_data/epilepsy'
    };

% Training dataset used to get mu/sig and confirm the expected geometry.
opts.trainDatasetFile = '/data/MEG/Research/SpikeDetection/DL_model/dataset_DL_ready_win_m250_p500_bp5_50.mat';
opts.fallbackTrainDatasetFiles = {
    '/MEG_data/AHW_SpikeAnalysis/Processed/Spike-NoSpike_Mat_files/dataset_DL_ready_win_m250_p500_bp5_50.mat'
    };

% Output held-out validation dataset.
opts.outFile = '/MEG_data/AHW_SpikeAnalysis/Processed/reviewer_training/dataset_DL_ready_reviewer_supervised_win_m250_p500_bp5_50.mat';
opts.planCsv = '/MEG_data/AHW_SpikeAnalysis/Processed/reviewer_training/dataset_DL_ready_reviewer_supervised_plan.csv';
opts.summaryCsv = '/MEG_data/AHW_SpikeAnalysis/Processed/reviewer_training/dataset_DL_ready_reviewer_supervised_summary.csv';

% Match the original model dataset construction.
opts.targetFs = 200;
opts.fullEpochWinSec = [-0.500 1.025];
opts.cropWinSec = [-0.250 0.500];
opts.expectedNChan = 306;
opts.keepFirstNChannels = 306;
opts.useBandpass = true;
opts.bpFreq = [5 50];
opts.bpOrder = 4;
opts.useSingle = true;

% Background/no-spike epochs.
opts.makeNoSpike = true;
opts.nNoSpikePerSpike = 1;
opts.excludeAroundEventsSec = 1.0;
opts.minNoSpikeSeparationSec = 1.0;

% If multiple reviewer folders contain the same event sample, keep one epoch
% and store reviewer/source provenance in the plan table.
opts.deduplicateReviewerEvents = true;

% Leave [] to keep every code in *_spk_DS.eve. Set [1001 1111] if needed.
opts.keepEventCodes = [];

opts.rngSeed = 20260811;
opts.batchSize = 128;
opts.overwrite = false;

% Subject-grouped split. No subject appears in more than one split.
opts.splitBy = 'subject';
opts.trainFrac = 0.70;
opts.valFrac = 0.15;
opts.testFrac = 0.15;

% Header fallbacks only used when a FIF header cannot be read.
opts.fallbackFsRaw = 1000;
opts.fallbackFirstSample = 0;

rng(opts.rngSeed);

%% ======================== INITIALIZE =====================================

if ~isempty(opts.ftRoot) && exist(opts.ftRoot, 'dir')
    addpath(opts.ftRoot);
    ft_defaults;
    ftMneRoot = fullfile(opts.ftRoot, 'external', 'mne');
    if exist(ftMneRoot, 'dir')
        addpath(genpath(ftMneRoot));
    end
end

assert(exist('ft_preprocessing', 'file') == 2, ...
    'FieldTrip not found. Check opts.ftRoot.');

[muTrain, sigTrain, trainInfo] = load_training_normalization(opts);

Fs = opts.targetFs;
nPreFull  = round(abs(opts.fullEpochWinSec(1)) * Fs);
nPostFull = round(abs(opts.fullEpochWinSec(2)) * Fs);
tFull = (-nPreFull:nPostFull) ./ Fs;
cropIdx = find(tFull >= opts.cropWinSec(1) & tFull <= opts.cropWinSec(2));
tsec = tFull(cropIdx);

C = numel(muTrain);
T = numel(cropIdx);

if C ~= opts.expectedNChan
    warning('Training mu has %d channels, expected %d.', C, opts.expectedNChan);
end

fprintf('Reviewer-supervised train/val/test epoch dataset\n');
fprintf('Full epoch: %.3f to %.3f sec (%d samples)\n', opts.fullEpochWinSec(1), opts.fullEpochWinSec(2), numel(tFull));
fprintf('Crop epoch: %.3f to %.3f sec (%d samples)\n', opts.cropWinSec(1), opts.cropWinSec(2), T);
fprintf('Normalization source: %s\n', trainInfo.sourceFile);

%% ======================== BUILD EVENT PLAN ===============================

Reviewed = build_reviewed_annot_table(opts.reviewAnnotDirs, opts.reviewAnnotPattern, opts.rawSearchDirs);
if isempty(Reviewed)
    warning(['No reviewer annot files were found. Update opts.reviewAnnotDirs ', ...
        'if you want held-out epochs gated by review evidence.']);
else
    fprintf('Reviewed annot files: %d reviewer-run file(s), %d unique run(s).\n', ...
        height(Reviewed), numel(unique(Reviewed.Base)));
end

TspikeAll = build_spike_event_table(opts, nPreFull, nPostFull, Reviewed);

if isempty(TspikeAll)
    error('No reviewer-final spike events were found after annot-file filtering. Check opts.referenceEveDirs and opts.reviewAnnotDirs.');
end

if opts.deduplicateReviewerEvents
    Tspike = deduplicate_spike_events(TspikeAll);
else
    Tspike = TspikeAll;
    Tspike.NReviewers = ones(height(Tspike), 1);
end

fprintf('\nSpike events: %d raw reviewer rows -> %d unique validation spikes.\n', ...
    height(TspikeAll), height(Tspike));

if opts.makeNoSpike
    Tno = build_nospike_event_table(Tspike, opts, nPreFull, nPostFull);
else
    Tno = table();
end

Plan = append_table(Tspike, Tno);
if isempty(Plan)
    error('Reviewer-supervised plan is empty.');
end

Plan.Subject = string(extract_subject_id_many(Plan.Base));
Plan.Split = assign_plan_splits(Plan, opts);
Plan = sortrows(Plan, {'Split','RawFile','Label','CenterSample'});
Plan.DatasetRow = (1:height(Plan))';
Plan.SplitRow = zeros(height(Plan), 1);
Plan.ExtractStatus = repmat(string('pending'), height(Plan), 1);

isTrain = Plan.Split == "train";
isVal   = Plan.Split == "val";
isTest  = Plan.Split == "test";
Plan.SplitRow(isTrain) = (1:sum(isTrain))';
Plan.SplitRow(isVal)   = (1:sum(isVal))';
Plan.SplitRow(isTest)  = (1:sum(isTest))';

nTotal = height(Plan);
nTrain = sum(isTrain);
nVal = sum(isVal);
nTest = sum(isTest);

y_train = double(Plan.Label(isTrain));
y_val   = double(Plan.Label(isVal));
y_test  = double(Plan.Label(isTest));
subject_id_train = cellstr(Plan.Subject(isTrain));
subject_id_val   = cellstr(Plan.Subject(isVal));
subject_id_test  = cellstr(Plan.Subject(isTest));
base_train = cellstr(Plan.Base(isTrain));
base_val   = cellstr(Plan.Base(isVal));
base_test  = cellstr(Plan.Base(isTest));
kind_train = cellstr(Plan.Kind(isTrain));
kind_val   = cellstr(Plan.Kind(isVal));
kind_test  = cellstr(Plan.Kind(isTest));
center_sample_train = double(Plan.CenterSample(isTrain));
center_sample_val   = double(Plan.CenterSample(isVal));
center_sample_test  = double(Plan.CenterSample(isTest));
center_time_sec_train = double(Plan.CenterTimeSec(isTrain));
center_time_sec_val   = double(Plan.CenterTimeSec(isVal));
center_time_sec_test  = double(Plan.CenterTimeSec(isTest));
trainSubj = cellstr(unique(Plan.Subject(isTrain), 'stable'));
valSubj   = cellstr(unique(Plan.Subject(isVal), 'stable'));
testSubj  = cellstr(unique(Plan.Subject(isTest), 'stable'));

fprintf('No-spike/background epochs: %d\n', sum(Plan.Label == 0));
fprintf('Total reviewer-supervised epochs: %d\n', nTotal);
fprintf('Split rows: train=%d | val=%d | test=%d\n', nTrain, nVal, nTest);
fprintf('Split spikes: train=%d | val=%d | test=%d\n', sum(y_train==1), sum(y_val==1), sum(y_test==1));
fprintf('Split no-spikes: train=%d | val=%d | test=%d\n', sum(y_train==0), sum(y_val==0), sum(y_test==0));

%% ======================== PREPARE OUTPUT =================================

outDir = fileparts(opts.outFile);
if ~exist(outDir, 'dir')
    mkdir(outDir);
end

if isfile(opts.outFile)
    if opts.overwrite
        backupFile = [opts.outFile '.bak_' datestr(now,'yyyymmdd_HHMMSS')];
        movefile(opts.outFile, backupFile);
        fprintf('Existing output backed up to:\n%s\n', backupFile);
    else
        error('Output file already exists. Set opts.overwrite=true or change opts.outFile:\n%s', opts.outFile);
    end
end

X_train = zeros(0, C, T, 'single');
X_val   = zeros(0, C, T, 'single');
X_test  = zeros(0, C, T, 'single');
mu = double(muTrain(:));
sig = double(sigTrain(:));

Tsummary = table();
Tsummary.N_total = nTotal;
Tsummary.N_spike = sum(Plan.Label == 1);
Tsummary.N_nospike = sum(Plan.Label == 0);
Tsummary.N_train = nTrain;
Tsummary.N_val = nVal;
Tsummary.N_test = nTest;
Tsummary.N_spike_train = sum(y_train == 1);
Tsummary.N_spike_val = sum(y_val == 1);
Tsummary.N_spike_test = sum(y_test == 1);
Tsummary.N_nospike_train = sum(y_train == 0);
Tsummary.N_nospike_val = sum(y_val == 0);
Tsummary.N_nospike_test = sum(y_test == 0);
Tsummary.N_subjects_train = numel(trainSubj);
Tsummary.N_subjects_val = numel(valSubj);
Tsummary.N_subjects_test = numel(testSubj);
Tsummary.N_bases = numel(unique(Plan.Base));
Tsummary.N_channels = C;
Tsummary.N_time = T;
Tsummary.Fs = Fs;
Tsummary.SplitBy = string(opts.splitBy);
Tsummary.TrainFrac = opts.trainFrac;
Tsummary.ValFrac = opts.valFrac;
Tsummary.TestFrac = opts.testFrac;
Tsummary.NormalizationSource = string(trainInfo.sourceFile);
Tsummary.ReferenceEventRoot = strjoin(string(opts.referenceEveDirs), '|');
Tsummary.N_reviewed_annot_files = height(Reviewed);
Tsummary.N_reviewed_unique_runs = numel(unique(Reviewed.Base));

validation = struct();
validation.kind = 'reviewer_supervised_train_val_test_epoch_dataset';
validation.note = 'Reviewer-final epochs split by subject into train/val/test. Use train for fine-tuning, val for model selection, and test once for final reporting.';
validation.reference = 'reviewer-final *_spk_DS.eve files';
validation.negativeClass = 'random background epochs excluding reviewer-final event neighborhoods';
validation.normalization = 'training_dataset_mu_sig';
validation.normalizationSource = trainInfo.sourceFile;
validation.reviewedAnnotFiles = Reviewed;
validation.eventPlan = Plan;
validation.tsec = tsec;
validation.fullTsec = tFull;
validation.cropIdx = cropIdx;
validation.options = opts;
validation.buildDate = datestr(now);

dataset = struct();
dataset.storage = 'reviewer_supervised_top_level_X_train_X_val_X_test';
dataset.note = 'Reviewer-supervised dataset with subject-grouped train/val/test split.';
dataset.X_train_variable = 'X_train';
dataset.X_val_variable = 'X_val';
dataset.X_test_variable = 'X_test';
dataset.y_train = y_train;
dataset.y_val = y_val;
dataset.y_test = y_test;
dataset.subject_id_train = subject_id_train;
dataset.subject_id_val = subject_id_val;
dataset.subject_id_test = subject_id_test;
dataset.base_train = base_train;
dataset.base_val = base_val;
dataset.base_test = base_test;
dataset.kind_train = kind_train;
dataset.kind_val = kind_val;
dataset.kind_test = kind_test;
dataset.center_sample_train = center_sample_train;
dataset.center_sample_val = center_sample_val;
dataset.center_sample_test = center_sample_test;
dataset.center_time_sec_train = center_time_sec_train;
dataset.center_time_sec_val = center_time_sec_val;
dataset.center_time_sec_test = center_time_sec_test;
dataset.trainSubj = trainSubj;
dataset.valSubj = valSubj;
dataset.testSubj = testSubj;
dataset.mu = mu;
dataset.sig = sig;
dataset.Fs = Fs;
dataset.tsec = tsec;
dataset.options = opts;
dataset.validation = validation;
dataset.fileSummary = Tsummary;
dataset.buildDate = datestr(now);

save(opts.outFile, ...
    'dataset', 'validation', 'Plan', 'Tsummary', ...
    'X_train','X_val','X_test', ...
    'y_train','y_val','y_test', ...
    'subject_id_train','subject_id_val','subject_id_test', ...
    'base_train','base_val','base_test', ...
    'trainSubj','valSubj','testSubj', ...
    'kind_train','kind_val','kind_test', ...
    'center_sample_train','center_sample_val','center_sample_test', ...
    'center_time_sec_train','center_time_sec_val','center_time_sec_test', ...
    'mu','sig','Fs','tsec','opts', ...
    '-v7.3');

m = matfile(opts.outFile, 'Writable', true);
if nTrain > 0, m.X_train(nTrain, C, T) = single(0); end
if nVal > 0,   m.X_val(nVal, C, T) = single(0); end
if nTest > 0,  m.X_test(nTest, C, T) = single(0); end

%% ======================== WRITE EPOCHS ===================================

fprintf('\nWriting normalized reviewer-supervised epochs...\n');

rawFiles = unique(Plan.RawFile, 'stable');
chanLabels = {};
rowsWritten = 0;
rowsFailed = 0;

for rf = 1:numel(rawFiles)
    rawFile = char(rawFiles(rf));
    idxRaw = find(Plan.RawFile == rawFiles(rf));
    fprintf('\n[%d/%d] %s | epochs=%d\n', rf, numel(rawFiles), rawFile, numel(idxRaw));

    try
        [x, chanLabels, FsData] = load_meg_as_matrix(rawFile, opts);
    catch ME
        warning('Could not load raw file. Marking rows failed:\n%s\n%s', rawFile, ME.message);
        Plan.ExtractStatus(idxRaw) = string('raw_load_failed');
        rowsFailed = rowsFailed + numel(idxRaw);
        continue;
    end

    if abs(FsData - Fs) > 1e-6
        warning('Loaded Fs %.6f differs from target Fs %.6f for %s.', FsData, Fs, rawFile);
    end

    if size(x,1) ~= C
        warning('Channel count mismatch for %s: loaded=%d, expected=%d.', rawFile, size(x,1), C);
    end

    nBatches = ceil(numel(idxRaw) / opts.batchSize);
    for bb = 1:nBatches
        sel = idxRaw((bb-1)*opts.batchSize + 1 : min(bb*opts.batchSize, numel(idxRaw)));
        centers = Plan.CenterSample(sel);

        valid = centers > nPreFull & centers <= (size(x,2) - nPostFull);
        if any(~valid)
            bad = sel(~valid);
            Plan.ExtractStatus(bad) = string('outside_loaded_data');
            rowsFailed = rowsFailed + numel(bad);
        end

        goodSel = sel(valid);
        goodCenters = centers(valid);
        if isempty(goodSel)
            continue;
        end

        E = extract_epochs_NTC(x, goodCenters, nPreFull, nPostFull, opts.useSingle);

        if opts.useBandpass
            E = bandpass_events_NTC(E, Fs, opts.bpFreq, opts.bpOrder);
        end

        E = E(:, cropIdx, :);            % N x time x channels
        Xb = permute(E, [1 3 2]);        % N x channels x time
        Xb = normalize_batch_NCT(Xb, muTrain, sigTrain);

        assign_epoch_batch_to_split(m, Plan, goodSel, Xb);
        Plan.ExtractStatus(goodSel) = string('ok');
        rowsWritten = rowsWritten + numel(goodSel);

        if mod(rowsWritten, 1000) < numel(goodSel)
            fprintf('  wrote %d / %d epochs\n', rowsWritten, nTotal);
        end
    end
end

Tsummary.RowsWritten = rowsWritten;
Tsummary.RowsFailed = rowsFailed;
validation.eventPlan = Plan;
validation.chanLabels = chanLabels;
validation.rowsWritten = rowsWritten;
validation.rowsFailed = rowsFailed;
validation.completedDate = datestr(now);
dataset.validation = validation;
dataset.fileSummary = Tsummary;
dataset.completedDate = datestr(now);

save(opts.outFile, 'dataset', 'validation', 'Reviewed', 'Plan', 'Tsummary', '-append');

writetable(Plan, opts.planCsv);
writetable(Tsummary, opts.summaryCsv);

fprintf('\nSaved reviewer-supervised dataset:\n%s\n', opts.outFile);
fprintf('Saved plan CSV:\n%s\n', opts.planCsv);
fprintf('Saved summary CSV:\n%s\n', opts.summaryCsv);
fprintf('Rows written: %d | failed: %d\n', rowsWritten, rowsFailed);

fprintf('\nVariables in saved file:\n');
whos('-file', opts.outFile)

fprintf('\nStep12a complete.\n');

%% ======================== LOCAL FUNCTIONS ================================

function [mu, sig, info] = load_training_normalization(opts)
    candidates = [{opts.trainDatasetFile}; opts.fallbackTrainDatasetFiles(:)];
    fn = '';
    for i = 1:numel(candidates)
        if exist(candidates{i}, 'file')
            fn = candidates{i};
            break;
        end
    end
    if isempty(fn)
        error('Could not find training dataset file. Update opts.trainDatasetFile.');
    end

    S = load(fn, 'mu', 'sig', 'dataset', 'Fs');
    if isfield(S, 'mu') && isfield(S, 'sig')
        mu = double(S.mu(:));
        sig = double(S.sig(:));
    elseif isfield(S, 'dataset') && isfield(S.dataset, 'mu') && isfield(S.dataset, 'sig')
        mu = double(S.dataset.mu(:));
        sig = double(S.dataset.sig(:));
    else
        error('Training dataset does not contain mu/sig: %s', fn);
    end
    sig(sig == 0 | isnan(sig)) = 1;
    mu(isnan(mu)) = 0;

    info = struct();
    info.sourceFile = fn;
    if isfield(S, 'Fs')
        info.Fs = S.Fs;
    elseif isfield(S, 'dataset') && isfield(S.dataset, 'Fs')
        info.Fs = S.dataset.Fs;
    else
        info.Fs = NaN;
    end
end

function Reviewed = build_reviewed_annot_table(annotDirs, pattern, rawSearchDirs)
    Reviewed = table();
    files = list_files_recursive(annotDirs, pattern);
    rows = {};

    for ii = 1:numel(files)
        annotFile = files{ii};
        base = infer_base_from_filename(annotFile);
        reviewer = infer_reviewer_from_path(annotFile);
        rawFile = find_matching_raw_file(base, rawSearchDirs);
        hasRaw = ~isempty(rawFile) && exist(rawFile, 'file');
        rows(end+1,:) = {char(base), char(reviewer), annotFile, rawFile, hasRaw}; 
    end

    if isempty(rows)
        return;
    end

    Reviewed = cell2table(rows, 'VariableNames', {'Base','Reviewer','AnnotFile','RawFile','HasRaw'});
    key = strcat(string(Reviewed.Reviewer), "|", string(Reviewed.Base), "|", string(Reviewed.AnnotFile));
    [~, ia] = unique(key, 'stable');
    Reviewed = Reviewed(ia,:);
end

function tf = has_matching_reviewed_annot(base, reviewer, Reviewed)
    if isempty(Reviewed)
        tf = false;
        return;
    end
    key = strcat(string(reviewer), "|", string(base));
    reviewedKey = strcat(string(Reviewed.Reviewer), "|", string(Reviewed.Base));
    tf = any(reviewedKey == key);
    if ~tf
        % Fallback for unexpected blank reviewer inference.
        tf = any(string(Reviewed.Base) == string(base));
    end
end
function T = build_spike_event_table(opts, nPreFull, nPostFull, Reviewed)
    T = table();
    eveFiles = list_files_recursive(opts.referenceEveDirs, opts.referenceEvePattern);
    fprintf('Reviewer-final EVE files found: %d\n', numel(eveFiles));

    for ii = 1:numel(eveFiles)
        eveFile = eveFiles{ii};
        base = infer_base_from_filename(eveFile);
        reviewer = infer_reviewer_from_path(eveFile);
        if opts.requireAnnotForSpikeEvents && ~isempty(Reviewed) && ...
                ~has_matching_reviewed_annot(base, reviewer, Reviewed)
            continue;
        end

        rawFile = find_matching_raw_file(base, opts.rawSearchDirs);

        if isempty(rawFile)
            warning('No matching raw FIF found for %s', eveFile);
            continue;
        end

        try
            E = read_eve_numeric(eveFile);
        catch ME
            warning('Could not read EVE file:\n%s\n%s', eveFile, ME.message);
            continue;
        end
        if isempty(E)
            continue;
        end

        sampleRaw = E(:,1);
        [eventTimeSec, code] = extract_eve_time_and_code(E);

        if ~isempty(opts.keepEventCodes)
            keepCode = ismember(round(code), opts.keepEventCodes);
            sampleRaw = sampleRaw(keepCode);
            eventTimeSec = eventTimeSec(keepCode);
            code = code(keepCode);
        end

        keepFinite = isfinite(sampleRaw) & sampleRaw ~= 0;
        sampleRaw = sampleRaw(keepFinite);
        eventTimeSec = eventTimeSec(keepFinite);
        code = code(keepFinite);

        if isempty(sampleRaw)
            continue;
        end

        [FsRaw, firstSample, nSamplesRaw, durationSec] = read_raw_timing(rawFile, opts); %#ok<ASGLU>
        if ~isfinite(durationSec) || durationSec <= 0
            nTimeTarget = estimate_target_length_from_events(sampleRaw, eventTimeSec, FsRaw, ...
                opts.targetFs, nPreFull, nPostFull);
            durationSec = nTimeTarget ./ opts.targetFs;
            warning('Using EVE-derived duration for %s (%.3f sec). Header timing was unavailable.', rawFile, durationSec);
        else
            nTimeTarget = max(1, round(durationSec * opts.targetFs));
        end

        [centerSample, firstUsed] = map_event_samples_to_target(sampleRaw, eventTimeSec, FsRaw, firstSample, ...
            opts.targetFs, nTimeTarget, nPreFull, nPostFull);

        valid = centerSample > nPreFull & centerSample <= (nTimeTarget - nPostFull);
        if ~any(valid)
            warning('No valid event epochs after boundary check: %s', eveFile);
            continue;
        end

        sampleRaw = sampleRaw(valid);
        code = code(valid);
        centerSample = centerSample(valid);
        n = numel(centerSample);

        Ti = table();
        Ti.Base = repmat(string(base), n, 1);
        Ti.RawFile = repmat(string(rawFile), n, 1);
        Ti.Kind = repmat(string('reviewer_spike'), n, 1);
        Ti.Label = ones(n, 1);
        Ti.CenterSample = double(centerSample(:));
        Ti.CenterTimeSec = (double(centerSample(:)) - 1) ./ opts.targetFs;
        Ti.EventSampleRaw = double(sampleRaw(:));
        Ti.EventCode = double(code(:));
        Ti.Reviewer = repmat(string(reviewer), n, 1);
        Ti.SourceFile = repmat(string(eveFile), n, 1);
        Ti.NReviewers = ones(n, 1);
        Ti.FsRaw = repmat(double(FsRaw), n, 1);
        Ti.FirstSampleHeader = repmat(double(firstSample), n, 1);
        Ti.FirstSampleUsed = repmat(double(firstUsed), n, 1);
        Ti.NTimeTarget = repmat(double(nTimeTarget), n, 1);

        T = append_table(T, Ti);
    end
end
function Tuni = deduplicate_spike_events(T)
    Tuni = table();
    key = strcat(T.Base, '|', string(round(T.CenterSample)));
    [~, ~, g] = unique(key, 'stable');

    for kk = 1:max(g)
        idx = find(g == kk);
        row = T(idx(1), :);
        row.Reviewer = strjoin(unique(T.Reviewer(idx), 'stable'), '+');
        row.SourceFile = strjoin(unique(T.SourceFile(idx), 'stable'), '|');
        row.NReviewers = numel(unique(T.Reviewer(idx), 'stable'));
        Tuni = append_table(Tuni, row);
    end
end

function Tno = build_nospike_event_table(Tspike, opts, nPreFull, nPostFull)
    Tno = table();
    bases = unique(Tspike.Base, 'stable');

    for bb = 1:numel(bases)
        base = bases(bb);
        idx = find(Tspike.Base == base);
        if isempty(idx)
            continue;
        end

        rawFile = Tspike.RawFile(idx(1));
        nTimeTarget = Tspike.NTimeTarget(idx(1));
        avoidCenters = Tspike.CenterSample(idx);
        nNeed = max(1, round(numel(idx) * opts.nNoSpikePerSpike));

        noCenters = pick_nospike_centers(nTimeTarget, nNeed, avoidCenters, ...
            nPreFull, nPostFull, opts.targetFs, opts);

        if isempty(noCenters)
            warning('No background epochs found for %s', base);
            continue;
        end

        n = numel(noCenters);
        Ti = table();
        Ti.Base = repmat(base, n, 1);
        Ti.RawFile = repmat(rawFile, n, 1);
        Ti.Kind = repmat(string('random_background'), n, 1);
        Ti.Label = zeros(n, 1);
        Ti.CenterSample = double(noCenters(:));
        Ti.CenterTimeSec = (double(noCenters(:)) - 1) ./ opts.targetFs;
        Ti.EventSampleRaw = nan(n, 1);
        Ti.EventCode = zeros(n, 1);
        Ti.Reviewer = repmat(string(''), n, 1);
        Ti.SourceFile = repmat(string(''), n, 1);
        Ti.NReviewers = zeros(n, 1);
        Ti.FsRaw = repmat(Tspike.FsRaw(idx(1)), n, 1);
        Ti.FirstSampleHeader = repmat(Tspike.FirstSampleHeader(idx(1)), n, 1);
        Ti.FirstSampleUsed = repmat(Tspike.FirstSampleUsed(idx(1)), n, 1);
        Ti.NTimeTarget = repmat(nTimeTarget, n, 1);

        Tno = append_table(Tno, Ti);
    end
end

function files = list_files_recursive(dirs0, pattern)
    files = {};
    if isempty(dirs0)
        return;
    end
    if ischar(dirs0) || isstring(dirs0)
        dirs0 = cellstr(dirs0);
    end
    for d = 1:numel(dirs0)
        root = dirs0{d};
        if ~exist(root, 'dir')
            continue;
        end
        L = dir(fullfile(root, '**', pattern));
        L = L(~[L.isdir]);
        for i = 1:numel(L)
            files{end+1,1} = fullfile(L(i).folder, L(i).name); 
        end
    end
    files = unique(files, 'stable');
end

function E = read_eve_numeric(fn)
    txt = fileread(fn);
    lines = regexp(txt, '\r\n|\n|\r', 'split');
    rows = {};
    maxCols = 0;
    for i = 1:numel(lines)
        s = strtrim(lines{i});
        if isempty(s) || startsWith(s, '#')
            continue;
        end
        nums = sscanf(s, '%f')';
        if isempty(nums)
            continue;
        end
        rows{end+1,1} = nums; 
        maxCols = max(maxCols, numel(nums));
    end
    if isempty(rows)
        E = [];
        return;
    end
    E = nan(numel(rows), maxCols);
    for i = 1:numel(rows)
        E(i,1:numel(rows{i})) = rows{i};
    end
    E = E(~isnan(E(:,1)), :);
end

function [eventTimeSec, code] = extract_eve_time_and_code(E)
    n = size(E, 1);
    eventTimeSec = nan(n, 1);
    if size(E,2) >= 2
        t = double(E(:,2));
        if any(isfinite(t) & t > 0)
            eventTimeSec = t;
        end
    end

    code = ones(n, 1);
    if size(E,2) >= 4 && any(isfinite(E(:,4)) & E(:,4) ~= 0)
        code = double(E(:,4));
    elseif size(E,2) >= 3 && any(isfinite(E(:,3)) & E(:,3) ~= 0)
        code = double(E(:,3));
    end
end

function nTimeTarget = estimate_target_length_from_events(sampleRaw, eventTimeSec, FsRaw, FsTarget, nPre, nPost)
    candidates = [double(nPre + nPost + 1)];
    sampleRaw = double(sampleRaw(:));
    eventTimeSec = double(eventTimeSec(:));

    if any(isfinite(eventTimeSec) & eventTimeSec > 0)
        candidates(end+1) = ceil(max(eventTimeSec(isfinite(eventTimeSec) & eventTimeSec > 0)) .* FsTarget) + nPre + nPost + 1; 
    end
    if any(isfinite(sampleRaw) & sampleRaw > 0)
        candidates(end+1) = ceil(max(sampleRaw(isfinite(sampleRaw) & sampleRaw > 0))) + nPost + 1; 
    end
    if isfinite(FsRaw) && FsRaw > 0 && any(isfinite(sampleRaw) & sampleRaw > 0)
        candidates(end+1) = ceil(max(sampleRaw(isfinite(sampleRaw) & sampleRaw > 0)) ./ FsRaw .* FsTarget) + nPre + nPost + 1; 
    end

    nTimeTarget = max(1, max(candidates));
end
function [centerSample, firstUsed] = map_event_samples_to_target(sampleRaw, eventTimeSec, FsRaw, firstSample, FsTarget, nTimeTarget, nPre, nPost)
    sampleRaw = double(sampleRaw(:));
    eventTimeSec = double(eventTimeSec(:));

    centerTarget = round(sampleRaw);
    centerHeader = round(((sampleRaw - double(firstSample)) ./ double(FsRaw)) .* FsTarget) + 1;
    centerZero = round((sampleRaw ./ double(FsRaw)) .* FsTarget) + 1;
    centerTime = nan(size(sampleRaw));
    hasTime = isfinite(eventTimeSec) & eventTimeSec > 0;
    centerTime(hasTime) = round(eventTimeSec(hasTime) .* FsTarget) + 1;

    scoreTarget = sum(centerTarget > nPre & centerTarget <= (nTimeTarget - nPost));
    scoreHeader = sum(centerHeader > nPre & centerHeader <= (nTimeTarget - nPost));
    scoreZero = sum(centerZero > nPre & centerZero <= (nTimeTarget - nPost));
    scoreTime = sum(centerTime > nPre & centerTime <= (nTimeTarget - nPost));

    scores = [scoreTarget scoreHeader scoreZero scoreTime];
    [~, choice] = max(scores);

    % If the EVE file has a time column, use sample/time consistency to avoid
    % mistaking raw 1000-Hz samples for already-downsampled 200-Hz samples.
    goodTime = hasTime & isfinite(sampleRaw) & sampleRaw > 0;
    if any(goodTime)
        ratio = sampleRaw(goodTime) ./ eventTimeSec(goodTime);
        ratio = ratio(isfinite(ratio));
        fsFromEve = median(ratio);
        if isfinite(fsFromEve)
            closeToTarget = abs(fsFromEve - FsTarget) <= max(1, 0.02 * FsTarget);
            closeToRaw = isfinite(FsRaw) && FsRaw > 0 && abs(fsFromEve - FsRaw) <= max(1, 0.02 * FsRaw);
            if closeToTarget && scoreTarget == max(scores)
                choice = 1;
            elseif closeToRaw
                if scoreHeader >= scoreZero && scoreHeader > 0
                    choice = 2;
                elseif scoreZero > 0
                    choice = 3;
                end
            elseif scoreTime == max(scores) && scoreTime > 0
                choice = 4;
            end
        end
    elseif abs(double(FsRaw) - double(FsTarget)) < 1e-6 && scoreTarget == max(scores)
        choice = 1;
    end

    switch choice
        case 1
            centerSample = centerTarget;
            firstUsed = NaN;  % already target/downsampled sample index
        case 2
            centerSample = centerHeader;
            firstUsed = double(firstSample);
        case 3
            centerSample = centerZero;
            firstUsed = 0;
        case 4
            centerSample = centerTime;
            firstUsed = NaN;  % mapped from EVE time column
    end

    centerSample = double(centerSample(:));
end
function rawFile = find_matching_raw_file(base, searchDirs)
    rawFile = '';
    base = char(base);
    base0 = regexprep(base, '_spk_DS$', '');
    base0 = regexprep(base0, '_model_candidates.*$', '');
    base0 = regexprep(base0, '_classic_.*$', '');
    pats = unique({[base0 '.fif'], [base0 '.fif.gz'], [base0 '*raw*.fif'], [base0 '*fif*'], ['*' base0 '*fif*']}, 'stable');

    for d = 1:numel(searchDirs)
        root = searchDirs{d};
        if ~exist(root, 'dir')
            continue;
        end
        for p = 1:numel(pats)
            L = dir(fullfile(root, '**', pats{p}));
            L = L(~[L.isdir]);
            if ~isempty(L)
                rawFile = choose_best_raw_hit(L, base0);
                return;
            end
        end
    end
end

function rawFile = choose_best_raw_hit(L, base)
    names = string({L.name})';
    score = zeros(numel(L), 1);
    score = score + 10 * contains(names, base);
    score = score + 5  * contains(lower(names), 'ecgclean');
    score = score + 3  * contains(lower(names), '_raw');
    score = score - 10 * contains(lower(names), '-eve');
    score = score - 10 * contains(lower(names), '-annot');
    [~, idx] = max(score);
    rawFile = fullfile(L(idx).folder, L(idx).name);
end

function [FsRaw, firstSample, nSamplesRaw, durationSec] = read_raw_timing(rawFile, opts)
    FsRaw = opts.fallbackFsRaw;
    firstSample = opts.fallbackFirstSample;
    nSamplesRaw = NaN;
    durationSec = NaN;

    if isempty(rawFile) || ~exist(rawFile, 'file')
        return;
    end

    try
        hdr = ft_read_header(rawFile);
        if isfield(hdr, 'Fs') && ~isempty(hdr.Fs)
            FsRaw = double(hdr.Fs);
        end
        if isfield(hdr, 'nSamples') && ~isempty(hdr.nSamples)
            nSamplesRaw = double(hdr.nSamples);
            durationSec = nSamplesRaw ./ FsRaw;
        end
        firstSample = get_first_sample_from_header(hdr, FsRaw);
    catch ME
        warning('Could not read raw header for %s\n%s', rawFile, ME.message);
    end

    if ~isfinite(durationSec) || durationSec <= 0
        if isfinite(nSamplesRaw) && nSamplesRaw > 0 && isfinite(FsRaw) && FsRaw > 0
            durationSec = nSamplesRaw ./ FsRaw;
        else
            durationSec = NaN;
        end
    end
end

function firstSample = get_first_sample_from_header(hdr, Fs)
    firstSample = 0;
    paths = {
        {'orig','raw','first_samp'}
        {'orig','info','first_samp'}
        {'orig','first_samp'}
        {'FirstSample'}
        {'firstSample'}
        };
    for c = 1:numel(paths)
        try
            val = hdr;
            path = paths{c};
            for p = 1:numel(path)
                val = val.(path{p});
            end
            if isnumeric(val) && isscalar(val) && isfinite(val) && abs(double(val) - double(Fs)) > eps
                firstSample = double(val);
                return;
            end
        catch
        end
    end
end

function [x, chanLabels, Fs] = load_meg_as_matrix(rawFile, opts)
    cfg = [];
    cfg.dataset = rawFile;
    cfg.continuous = 'yes';
    cfg.channel = 'MEG';

    data = ft_preprocessing(cfg);
    Fs0 = data.fsample;

    if ~isempty(opts.targetFs) && opts.targetFs > 0 && abs(Fs0 - opts.targetFs) > 1e-6
        cfg = [];
        cfg.resamplefs = opts.targetFs;
        cfg.detrend = 'no';
        cfg.demean = 'no';
        data = ft_resampledata(cfg, data);
    end

    x = data.trial{1};
    chanLabels = data.label(:);
    Fs = data.fsample;

    if ~isempty(opts.keepFirstNChannels) && numel(chanLabels) > opts.keepFirstNChannels
        keep = 1:opts.keepFirstNChannels;
        x = x(keep, :);
        chanLabels = chanLabels(keep);
    end
end

function E = extract_epochs_NTC(x, centers, nPre, nPost, useSingle)
    centers = round(centers(:));
    n = numel(centers);
    nChan = size(x,1);
    nSamp = nPre + nPost + 1;
    if useSingle
        E = zeros(n, nSamp, nChan, 'single');
    else
        E = zeros(n, nSamp, nChan);
    end
    for i = 1:n
        idx = (centers(i)-nPre):(centers(i)+nPost);
        seg = x(:, idx)';
        if useSingle
            E(i,:,:) = single(seg);
        else
            E(i,:,:) = seg;
        end
    end
end

function Eout = bandpass_events_NTC(E, Fs, bpFreq, filtOrder)
    if isempty(E)
        Eout = E;
        return;
    end
    if bpFreq(2) >= Fs/2
        error('Upper bandpass frequency %.2f must be below Nyquist %.2f.', bpFreq(2), Fs/2);
    end
    [b, a] = butter(filtOrder, bpFreq ./ (Fs/2), 'bandpass');
    Eclass = class(E);
    Eout = zeros(size(E), 'like', E);
    for ii = 1:size(E,1)
        X = squeeze(E(ii,:,:));
        if size(X,1) < 3 * max(numel(a), numel(b))
            Xf = X;
        else
            Xf = filtfilt(b, a, double(X));
        end
        if strcmp(Eclass, 'single')
            Eout(ii,:,:) = single(Xf);
        else
            Eout(ii,:,:) = Xf;
        end
    end
end

function Xn = normalize_batch_NCT(X, mu, sig)
    mu = single(mu(:));
    sig = single(sig(:));
    sig(sig == 0 | isnan(sig)) = 1;
    mu(isnan(mu)) = 0;
    Xn = single(X);
    for c = 1:numel(mu)
        Xn(:,c,:) = (Xn(:,c,:) - mu(c)) ./ sig(c);
    end
end

function noCenters = pick_nospike_centers(nTimeData, nNeed, avoidCenters, nPre, nPost, Fs, opts)
    valid = true(round(nTimeData), 1);
    valid(1:min(nPre, numel(valid))) = false;
    valid(max(1, numel(valid)-nPost+1):end) = false;

    avoidRadius = round(opts.excludeAroundEventsSec * Fs);
    avoidCenters = round(avoidCenters(:));
    avoidCenters = avoidCenters(avoidCenters >= 1 & avoidCenters <= numel(valid));
    for i = 1:numel(avoidCenters)
        lo = max(1, avoidCenters(i) - avoidRadius);
        hi = min(numel(valid), avoidCenters(i) + avoidRadius);
        valid(lo:hi) = false;
    end

    candidates = find(valid);
    if isempty(candidates)
        noCenters = [];
        return;
    end

    candidates = candidates(randperm(numel(candidates)));
    minSep = round(opts.minNoSpikeSeparationSec * Fs);
    noCenters = [];
    for i = 1:numel(candidates)
        c = candidates(i);
        if isempty(noCenters) || all(abs(c - noCenters) > minSep)
            noCenters(end+1,1) = c; 
        end
        if numel(noCenters) >= nNeed
            break;
        end
    end
end

function reviewer = infer_reviewer_from_path(fn)
    [parent, ~, ~] = fileparts(fn);
    [~, parentName, ~] = fileparts(parent);
    known = ["Adi","Josh","Manoj","Pradeep"];
    hit = find(strcmpi(parentName, known), 1, 'first');
    if isempty(hit)
        reviewer = string('');
    else
        reviewer = known(hit);
    end
end

function base = infer_base_from_filename(fn)
    [~, nm, ~] = fileparts(fn);
    base = char(nm);
    base = regexprep(base, '-annot$', '');
    base = regexprep(base, '-eve$', '');
    base = regexprep(base, '_eve$', '');
    base = regexprep(base, '_spk_DS$', '');
    base = regexprep(base, '_nospk_DS$', '');
    base = regexprep(base, '_no_spk_DS$', '');
    base = regexprep(base, '_nospike_DS$', '');
    base = regexprep(base, '_model_candidates.*$', '');
    base = regexprep(base, '_classic_.*$', '');
    base = regexprep(base, '_interactive_reviewed.*$', '');
    base = regexprep(base, '_reviewed$', '');
    base = regexprep(base, '_final$', '');
end

function sid = extract_subject_id_one(base)
    tok = regexp(char(base), '^(.*)_Run\d+', 'tokens', 'once');
    if ~isempty(tok)
        sid = tok{1};
    else
        sid = char(base);
    end
end

function sid = extract_subject_id_many(baseList)
    sid = cell(numel(baseList), 1);
    for i = 1:numel(baseList)
        sid{i} = extract_subject_id_one(baseList(i));
    end
end

function split = assign_plan_splits(Plan, opts)
    subjects = unique(Plan.Subject, 'stable');
    nSubj = numel(subjects);
    if nSubj < 3
        error('Need at least 3 subjects for train/val/test split; found %d.', nSubj);
    end

    order = randperm(nSubj);
    subjects = subjects(order);

    nTrain = max(1, floor(opts.trainFrac * nSubj));
    nVal = max(1, floor(opts.valFrac * nSubj));
    if nTrain + nVal >= nSubj
        nVal = max(1, nSubj - nTrain - 1);
    end
    nTest = nSubj - nTrain - nVal;
    if nTest < 1
        nTest = 1;
        nTrain = max(1, nSubj - nVal - nTest);
    end

    trainSubj = subjects(1:nTrain);
    valSubj = subjects(nTrain+1:nTrain+nVal);
    testSubj = subjects(nTrain+nVal+1:end);

    split = strings(height(Plan), 1);
    split(ismember(Plan.Subject, trainSubj)) = "train";
    split(ismember(Plan.Subject, valSubj)) = "val";
    split(ismember(Plan.Subject, testSubj)) = "test";

    if any(split == "")
        error('Internal split assignment failed for %d rows.', sum(split == ""));
    end

    fprintf('Subject split: train=%d | val=%d | test=%d\n', numel(trainSubj), numel(valSubj), numel(testSubj));
end

function assign_epoch_batch_to_split(m, Plan, goodSel, Xb)
    splitNames = ["train","val","test"];
    for ss = 1:numel(splitNames)
        name = splitNames(ss);
        mask = Plan.Split(goodSel) == name;
        if ~any(mask)
            continue;
        end
        rows = Plan.SplitRow(goodSel(mask));
        Xwrite = Xb(mask,:,:);
        [rows, ord] = sort(rows(:));
        Xwrite = Xwrite(ord,:,:);
        switch name
            case "train"
                m.X_train(rows,:,:) = Xwrite;
            case "val"
                m.X_val(rows,:,:) = Xwrite;
            case "test"
                m.X_test(rows,:,:) = Xwrite;
        end
    end
end

function T = append_table(T, Ti)
    if isempty(Ti)
        return;
    end
    if isempty(T)
        T = Ti;
    else
        T = [T; Ti]; 
    end
end
