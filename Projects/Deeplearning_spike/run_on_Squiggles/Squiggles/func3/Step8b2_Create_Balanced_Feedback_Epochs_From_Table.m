function feedback = Step8b2_Create_Balanced_Feedback_Epochs_From_Table(trainingTableFile, feedbackDir, modelFile, datasetFileOverride, outFile)
%% ------------------------------------------------------------------------
% Step9_Create_Balanced_Feedback_Epochs_From_Table.m
%
% Convert Step8_feedback_training_table_train_balanced.csv into model-shaped
% feedback epochs for fine-tuning.
%
% Input:
%   Step8_feedback_training_table_train_balanced.csv
%
% Output:
%   feedback_round01_balanced_epochs.mat
%
% Output variables:
%   feedback.X       N x C x T single, normalized like model training data
%   feedback.y       N x 1 double, 1 spike / 0 no-spike
%   feedback.w       N x 1 double, sample weight from Step8 trainWeight
%   feedback.T       rows used for extraction
%   X_feedback, y_feedback, w_feedback for older scripts
%
% Usage:
%   Step9_Create_Balanced_Feedback_Epochs_From_Table
%
%   feedbackDir = '/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500';
%   modelFile = '/home/vyoussofzadeh/Data/DL_model/Step5_lowmem_CNN1D_bp5_50_m250_p500_20260604_134703.mat';
%   Step9_Create_Balanced_Feedback_Epochs_From_Table([], feedbackDir, modelFile);
% -------------------------------------------------------------------------

clc;

%% ======================== USER SETTINGS =================================

opts.ftRoot  = '/data/MEG/meg_tools/fieldtrip/fieldtrip_2022';
opts.mneRoot = '/MEG_data/MEG_Tools/mne';

opts.feedbackDir = '/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500';
opts.trainingTableFile = fullfile(opts.feedbackDir, 'Step8_feedback_training_table_train_balanced.csv');
opts.outFile = fullfile(opts.feedbackDir, 'feedback_round01_balanced_epochs.mat');

% Base model used for continued training. Leave datasetFileOverride empty to
% use datasetFile saved inside the model MAT.
opts.modelFile = '/home/vyoussofzadeh/Data/DL_model/Step5_lowmem_CNN1D_bp5_50_m250_p500_20260604_134703.mat';
opts.datasetFileOverride = '';

opts.matchStep6Preprocessing = true;
opts.keepLabels = [0 1];
opts.saveQuickSummaryCsv = true;

if nargin >= 1 && ~isempty(trainingTableFile)
    opts.trainingTableFile = trainingTableFile;
end
if nargin >= 2 && ~isempty(feedbackDir)
    opts.feedbackDir = feedbackDir;
    if nargin < 1 || isempty(trainingTableFile)
        opts.trainingTableFile = fullfile(opts.feedbackDir, 'Step8_feedback_training_table_train_balanced.csv');
    end
    if nargin < 5 || isempty(outFile)
        opts.outFile = fullfile(opts.feedbackDir, 'feedback_round01_balanced_epochs.mat');
    end
end
if nargin >= 3 && ~isempty(modelFile)
    opts.modelFile = modelFile;
end
if nargin >= 4 && ~isempty(datasetFileOverride)
    opts.datasetFileOverride = datasetFileOverride;
end
if nargin >= 5 && ~isempty(outFile)
    opts.outFile = outFile;
end

%% ======================== INITIALIZE ====================================

if exist(opts.ftRoot, 'dir')
    addpath(opts.ftRoot);
    ft_defaults;
else
    error('FieldTrip folder not found: %s', opts.ftRoot);
end

if exist(opts.mneRoot, 'dir')
    addpath(genpath(opts.mneRoot));
end

rehash toolboxcache;

outDir = fileparts(opts.outFile);
if ~isempty(outDir) && ~exist(outDir, 'dir')
    mkdir(outDir);
end

if ~isfile(opts.trainingTableFile)
    error('Balanced training table not found:\n%s', opts.trainingTableFile);
end

if isempty(opts.modelFile) || ~isfile(opts.modelFile)
    error('Set opts.modelFile to the existing Step5 model MAT. Current value:\n%s', opts.modelFile);
end

fprintf('\nLoading balanced training table:\n%s\n', opts.trainingTableFile);
% Ttrain = readtable(opts.trainingTableFile, 'TextType','string');

Ttrain = readtable(opts.trainingTableFile, ...
    'Delimiter', ',', ...
    'ReadVariableNames', true, ...
    'TextType', 'string');

fprintf('Columns imported by Step8b2:\n');
disp(Ttrain.Properties.VariableNames');

requiredCols = {'trainLabel','trainWeight'};
for ii = 1:numel(requiredCols)
    if ~ismember(requiredCols{ii}, Ttrain.Properties.VariableNames)
        error('Training table is missing required column: %s', requiredCols{ii});
    end
end

label = double(Ttrain.trainLabel(:));
if ~ismember('rawFile', Ttrain.Properties.VariableNames)
    Ttrain.rawFile = strings(height(Ttrain), 1);
end
if ~ismember('eventSampleLocal', Ttrain.Properties.VariableNames)
    Ttrain.eventSampleLocal = nan(height(Ttrain), 1);
end

Ttrain = fill_missing_raw_files(Ttrain);
Ttrain = fill_missing_event_samples(Ttrain);

keep = ismember(label, opts.keepLabels) & isfinite(Ttrain.eventSampleLocal) & Ttrain.rawFile ~= "";

fprintf('Rows total: %d | usable for epoch extraction: %d | ignored: %d\n', ...
    height(Ttrain), sum(keep), sum(~keep));

Ttrain = Ttrain(keep,:);
label = label(keep);
weight = double(Ttrain.trainWeight(:));
weight(~isfinite(weight) | weight <= 0) = 0.5;

if height(Ttrain) == 0
    error('No usable rows found in balanced training table.');
end

%% ======================== MODEL SIZE / NORMALIZATION =====================

datasetFile = determine_dataset_file(opts.modelFile, opts);
[mu, sig, FsModel, Cmodel, Tmodel] = load_dataset_norm_and_size(datasetFile);

mu = single(mu(:));
sig = single(sig(:));
sig(sig == 0 | isnan(sig)) = 1;
mu(isnan(mu)) = 0;

nPre = round(0.250 * FsModel);
nPost = Tmodel - nPre - 1;
if nPost < 0
    error('Bad epoch size: Tmodel=%d, nPre=%d, nPost=%d.', Tmodel, nPre, nPost);
end

fprintf('\nFeedback epoch target:\n');
fprintf('FsModel = %.3f Hz\n', FsModel);
fprintf('Cmodel  = %d channels\n', Cmodel);
fprintf('Tmodel  = %d samples\n', Tmodel);
fprintf('nPre    = %d samples\n', nPre);
fprintf('nPost   = %d samples\n', nPost);

%% ======================== EXTRACT EPOCHS BY RAW FILE =====================

rawList = unique(string(Ttrain.rawFile));

X_cells = {};
y_cells = {};
w_cells = {};
T_cells = {};
center_cells = {};
skipTables = {};
chanLabelsUse = strings(Cmodel, 1);

for rr = 1:numel(rawList)
    rawFile = char(rawList(rr));
    rowMask = string(Ttrain.rawFile) == rawList(rr);
    Traw = Ttrain(rowMask,:);
    yraw = label(rowMask);
    wraw = weight(rowMask);

    fprintf('\n------------------------------------------------------------\n');
    fprintf('Raw file %d/%d | rows=%d:\n%s\n', rr, numel(rawList), height(Traw), rawFile);

    if ~isfile(rawFile)
        warning('Raw file missing, skipping rows:\n%s', rawFile);
        skipTables{end+1,1} = make_skip_table(Traw, "missing_raw"); 
        continue;
    end

    opts6 = get_opts6_for_rows(Traw);

    [dataMat, chanLabels, FsData] = load_continuous_meg(rawFile, FsModel, opts6, opts);

    if size(dataMat,1) < Cmodel
        warning('Raw data has %d MEG channels but model expects %d. Skipping raw file.', size(dataMat,1), Cmodel);
        skipTables{end+1,1} = make_skip_table(Traw, "too_few_channels"); 
        continue;
    end

    dataMat = single(dataMat(1:Cmodel,:));
    if all(chanLabelsUse == "")
        chanLabelsUse = string(chanLabels(1:Cmodel));
    end

    centerSampleLocal = round(double(Traw.eventSampleLocal(:)));

    [X_i, y_i, w_i, T_i, center_i, skip_i] = extract_weighted_epochs( ...
        Traw, yraw, wraw, centerSampleLocal, dataMat, mu, sig, nPre, nPost, Cmodel, Tmodel);

    T_i.rawFile = repmat(string(rawFile), height(T_i), 1);
    T_i.sampleMappingSource = repmat("Step8:eventSampleLocal", height(T_i), 1);

    fprintf('Extracted: %d | spike=%d | no-spike=%d | boundary skipped=%d | bad sample=%d\n', ...
        size(X_i,1), sum(y_i==1), sum(y_i==0), ...
        sum(skip_i.reason == "boundary"), sum(skip_i.reason == "bad_sample"));

    if size(X_i,1) > 0
        X_cells{end+1,1} = X_i; 
        y_cells{end+1,1} = y_i; 
        w_cells{end+1,1} = w_i; 
        T_cells{end+1,1} = T_i; 
        center_cells{end+1,1} = center_i; 
    end

    skip_i.rawFile = repmat(string(rawFile), height(skip_i), 1);
    skipTables{end+1,1} = skip_i; 
end

if isempty(X_cells)
    error('No usable balanced feedback epochs were extracted.');
end

X_feedback = cat(1, X_cells{:});
y_feedback = cat(1, y_cells{:});
w_feedback = cat(1, w_cells{:});
Tfeedback = vertcat(T_cells{:});
centerSampleLocal = vertcat(center_cells{:});

if isempty(skipTables)
    Tskip = table();
else
    Tskip = vertcat(skipTables{:});
end

fprintf('\n============================================================\n');
fprintf('Balanced feedback epochs extracted:\n');
fprintf('Total extracted: %d\n', size(X_feedback,1));
fprintf('Spike:          %d | weighted %.1f\n', sum(y_feedback==1), sum(w_feedback(y_feedback==1)));
fprintf('No-spike:       %d | weighted %.1f\n', sum(y_feedback==0), sum(w_feedback(y_feedback==0)));

if numel(unique(y_feedback)) < 2
    warning('Feedback contains only one class. Fine-tuning can become biased.');
end

%% ======================== SAVE FEEDBACK =================================

feedback = struct();
feedback.X = X_feedback;
feedback.y = y_feedback;
feedback.w = w_feedback;
feedback.T = Tfeedback;
feedback.centerSampleLocal = centerSampleLocal;
feedback.skipped = Tskip;
feedback.trainingTableFile = opts.trainingTableFile;
feedback.modelFile = opts.modelFile;
feedback.datasetFile = datasetFile;
feedback.Fs = FsModel;
feedback.C = Cmodel;
feedback.Tsamples = Tmodel;
feedback.nPre = nPre;
feedback.nPost = nPost;
feedback.chanLabels = chanLabelsUse;
feedback.mu = mu;
feedback.sig = sig;
feedback.opts_step9 = opts;
feedback.created = datestr(now);

save(opts.outFile, ...
    'feedback','X_feedback','y_feedback','w_feedback','Tfeedback', ...
    'centerSampleLocal','Tskip','opts','datasetFile', '-v7.3');

fprintf('\nSaved balanced feedback epochs:\n%s\n', opts.outFile);

if opts.saveQuickSummaryCsv
    Tsummary = table();
    Tsummary.N_feedback = size(X_feedback,1);
    Tsummary.N_spike = sum(y_feedback==1);
    Tsummary.N_nospike = sum(y_feedback==0);
    Tsummary.W_spike = sum(w_feedback(y_feedback==1));
    Tsummary.W_nospike = sum(w_feedback(y_feedback==0));
    Tsummary.N_skipped = height(Tskip);
    if ismember('templateSuggestion', Tfeedback.Properties.VariableNames)
        tmplSug = string(Tfeedback.templateSuggestion);
        Tsummary.N_template_spikelike = sum(tmplSug == "spike-like");
        Tsummary.N_template_uncertain = sum(tmplSug == "uncertain");
        Tsummary.N_template_weakmatch = sum(tmplSug == "weak-match");
    end

    if ismember('spikeWaveCorr', Tfeedback.Properties.VariableNames)
        tpl = Tfeedback.spikeWaveCorr;
        Tsummary.Mean_templateCorr_all = mean(tpl, 'omitnan');
        Tsummary.Mean_templateCorr_spike = mean(tpl(y_feedback == 1), 'omitnan');
        Tsummary.Mean_templateCorr_nospike = mean(tpl(y_feedback == 0), 'omitnan');
    end
    Tsummary.ModelFile = string(opts.modelFile);
    Tsummary.DatasetFile = string(datasetFile);

    [p, b, ~] = fileparts(opts.outFile);
    summaryCsv = fullfile(p, [b '_summary.csv']);
    writetable(Tsummary, summaryCsv);
    fprintf('Saved feedback epoch summary:\n%s\n', summaryCsv);
end

fprintf('\nStep9 complete. Use opts.outFile as Step8 fine-tune opts.feedbackFile.\n');
end

%% ======================== Helper functions ===============================

function datasetFile = determine_dataset_file(modelFile, opts)
if ~isempty(opts.datasetFileOverride)
    datasetFile = opts.datasetFileOverride;
    return;
end
M = load(modelFile, 'datasetFile');
if isfield(M, 'datasetFile') && ~isempty(M.datasetFile)
    datasetFile = M.datasetFile;
else
    error('Could not find datasetFile inside model. Set opts.datasetFileOverride.');
end
if ~isfile(datasetFile)
    error('Dataset file not found:\n%s\nSet opts.datasetFileOverride.', datasetFile);
end
end

function [mu, sig, Fs, C, T] = load_dataset_norm_and_size(datasetFile)
info = whos('-file', datasetFile);
names = {info.name};

if all(ismember({'mu','sig'}, names))
    S = load(datasetFile, 'mu','sig');
    mu = S.mu;
    sig = S.sig;
elseif ismember('dataset', names)
    S = load(datasetFile, 'dataset');
    mu = S.dataset.mu;
    sig = S.dataset.sig;
else
    error('Dataset file has neither mu/sig nor dataset.mu/dataset.sig.');
end

if ismember('Fs', names)
    S = load(datasetFile, 'Fs'); Fs = S.Fs;
elseif ismember('FsModel', names)
    S = load(datasetFile, 'FsModel'); Fs = S.FsModel;
elseif ismember('dataset', names)
    S = load(datasetFile, 'dataset');
    if isfield(S.dataset, 'Fs'), Fs = S.dataset.Fs; else, error('Cannot determine Fs.'); end
else
    error('Cannot determine Fs from dataset file.');
end

if ismember('X_train', names)
    infoX = info(strcmp(names,'X_train'));
    C = infoX.size(2);
    T = infoX.size(3);
elseif ismember('dataset', names)
    S = load(datasetFile, 'dataset');
    C = size(S.dataset.X_train,2);
    T = size(S.dataset.X_train,3);
else
    C = numel(mu);
    error('Cannot determine Tmodel from dataset file.');
end
end

function opts6 = get_opts6_for_rows(Traw)
opts6 = struct();
if ismember('sourceAutofeedbackFile', Traw.Properties.VariableNames)
    f = char(string(Traw.sourceAutofeedbackFile(1)));
    if isfile(f)
        S = load(f, 'opts6');
        if isfield(S, 'opts6')
            opts6 = S.opts6;
        end
    end
end
end


function T = fill_missing_raw_files(T)
raw = string(T.rawFile);
missing = raw == "" | ismissing(raw);
if ~any(missing)
    T.rawFile = raw;
    return;
end

for ii = find(missing(:))'
    raw(ii) = resolve_raw_file_for_row(T(ii,:));
end
T.rawFile = raw;
end

function rawFile = resolve_raw_file_for_row(Trow)
rawFile = "";
candidateCols = {'sourceStep6File','sourceAutofeedbackFile'};
for cc = 1:numel(candidateCols)
    nm = candidateCols{cc};
    if ~ismember(nm, Trow.Properties.VariableNames)
        continue;
    end
    matFile = char(string(Trow.(nm)(1)));
    if strcmp(matFile, '') || ~isfile(matFile)
        continue;
    end
    rawFile = read_raw_file_from_mat(matFile);
    if rawFile ~= ""
        return;
    end
end
end

function rawFile = read_raw_file_from_mat(matFile)
rawFile = "";
try
    S = load(matFile, 'rawFile', 'opts');
    if isfield(S, 'rawFile') && ~isempty(S.rawFile)
        rawFile = string(S.rawFile);
        return;
    end
    if isfield(S, 'opts') && isfield(S.opts, 'rawFile') && ~isempty(S.opts.rawFile)
        rawFile = string(S.opts.rawFile);
        return;
    end
catch
    rawFile = "";
end
end

function T = fill_missing_event_samples(T)
eventSample = double(T.eventSampleLocal(:));
missing = ~isfinite(eventSample);
if ~any(missing)
    T.eventSampleLocal = eventSample;
    return;
end

if ismember('eventTimeSec', T.Properties.VariableNames)
    eventTime = double(T.eventTimeSec(:));
    for ii = find(missing(:))'
        if isfinite(eventTime(ii))
            fs = resolve_fs_for_row(T(ii,:));
            if isfinite(fs) && fs > 0
                eventSample(ii) = round(eventTime(ii) * fs) + 1;
            end
        end
    end
end
T.eventSampleLocal = eventSample;
end

function fs = resolve_fs_for_row(Trow)
fs = nan;
if ismember('sourceStep6File', Trow.Properties.VariableNames)
    matFile = char(string(Trow.sourceStep6File(1)));
    if isfile(matFile)
        fs = read_fs_from_mat(matFile);
    end
end
if (~isfinite(fs) || fs <= 0) && ismember('sourceAutofeedbackFile', Trow.Properties.VariableNames)
    matFile = char(string(Trow.sourceAutofeedbackFile(1)));
    if isfile(matFile)
        fs = read_fs_from_mat(matFile);
    end
end
end

function fs = read_fs_from_mat(matFile)
fs = nan;
try
    S = load(matFile, 'FsData', 'FsModel', 'Fs', 'opts6');
    if isfield(S, 'FsData') && ~isempty(S.FsData), fs = double(S.FsData); return; end
    if isfield(S, 'FsModel') && ~isempty(S.FsModel), fs = double(S.FsModel); return; end
    if isfield(S, 'Fs') && ~isempty(S.Fs), fs = double(S.Fs); return; end
    if isfield(S, 'opts6') && isfield(S.opts6, 'fsTarget') && ~isempty(S.opts6.fsTarget)
        fs = double(S.opts6.fsTarget);
    end
catch
    fs = nan;
end
end
function [dataMat, chanLabels, Fs] = load_continuous_meg(rawFile, FsModel, opts6, opts)
cfg = [];
cfg.dataset = rawFile;
cfg.continuous = 'yes';
cfg.channel = 'MEG';

if opts.matchStep6Preprocessing && isfield(opts6, 'useBandpass') && opts6.useBandpass
    fprintf('Applying feedback extraction bandpass %.1f-%.1f Hz...\n', opts6.bpFreq(1), opts6.bpFreq(2));
    cfg.bpfilter = 'yes';
    cfg.bpfreq = opts6.bpFreq;
    cfg.bpfilttype = 'but';
    if isfield(opts6, 'bpOrder')
        cfg.bpfiltord = opts6.bpOrder;
    else
        cfg.bpfiltord = 4;
    end
    cfg.bpfiltdir = 'twopass';
end

data = ft_preprocessing(cfg);

targetFs = [];
if isfield(opts6, 'downsample') && opts6.downsample && isfield(opts6, 'fsTarget')
    targetFs = opts6.fsTarget;
elseif ~isempty(FsModel)
    targetFs = FsModel;
end

if ~isempty(targetFs) && abs(data.fsample - targetFs) > 1e-6
    fprintf('Resampling continuous data %.3f -> %.3f Hz...\n', data.fsample, targetFs);
    cfgRs = [];
    cfgRs.resamplefs = targetFs;
    cfgRs.detrend = 'no';
    data = ft_resampledata(cfgRs, data);
end

Fs = data.fsample;
dataMat = data.trial{1};
chanLabels = data.label(:);

if abs(Fs - FsModel) > 1e-6
    warning('Loaded Fs %.3f differs from model Fs %.3f.', Fs, FsModel);
end
end

function [X_feedback, y_feedback, w_feedback, Tfeedback, centerOut, Tskip] = extract_weighted_epochs( ...
    Traw, yraw, wraw, centerSampleLocal, dataMat, mu, sig, nPre, nPost, Cmodel, Tmodel)

N = height(Traw);
X_all = zeros(N, Cmodel, Tmodel, 'single');
valid = false(N,1);
skipReason = strings(N,1);

for ii = 1:N
    c = centerSampleLocal(ii);
    if ~isfinite(c) || c < 1
        skipReason(ii) = "bad_sample";
        continue;
    end
    idx = (c-nPre):(c+nPost);
    if min(idx) < 1 || max(idx) > size(dataMat,2) || numel(idx) ~= Tmodel
        skipReason(ii) = "boundary";
        continue;
    end

    x = single(dataMat(1:Cmodel, idx));
    x = bsxfun(@rdivide, bsxfun(@minus, x, mu), sig);
    X_all(ii,:,:) = reshape(x, [1 Cmodel Tmodel]);
    valid(ii) = true;
    skipReason(ii) = "";
end

X_feedback = X_all(valid,:,:);
y_feedback = double(yraw(valid));
w_feedback = double(wraw(valid));
Tfeedback = Traw(valid,:);
Tfeedback.feedbackLabel = y_feedback;
Tfeedback.feedbackWeightEpoch = w_feedback;
Tfeedback.centerSampleLocal_feedback = centerSampleLocal(valid);
centerOut = centerSampleLocal(valid);

Tskip = table();
Tskip.reviewRow = find(~valid);
Tskip.reason = skipReason(~valid);
end

function Tskip = make_skip_table(T, reason)
Tskip = table();
Tskip.reviewRow = (1:height(T))';
Tskip.reason = repmat(string(reason), height(T), 1);
if ismember('rawFile', T.Properties.VariableNames)
    Tskip.rawFile = string(T.rawFile);
end
end
