function feedback = Step8b_Add_Random_Background_NoSpike_Epochs(feedbackFile, outFile, optsIn)
%% ------------------------------------------------------------------------
% Step8d_Add_Random_Background_NoSpike_Epochs.m
%
% Add random background no-spike epochs to an existing feedback epoch MAT.
% Background centers are sampled from the same raw files but avoid all known
% candidate/reviewed event centers by a safety window.
%
% Input default:
%   feedback_round01_unbalanced_weighted_epochs.mat
%
% Output default:
%   feedback_round01_unbalanced_weighted_plus_background_epochs.mat
% -------------------------------------------------------------------------

clc;

if nargin < 1 || isempty(feedbackFile)
    feedbackFile = '/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500/feedback_round01_unbalanced_weighted_epochs.mat';
end
if nargin < 2 || isempty(outFile)
    [p,b,~] = fileparts(feedbackFile);
    b = regexprep(b, '_epochs$', '');
    outFile = fullfile(p, [b '_plus_background_epochs.mat']);
end
if nargin < 3 || isempty(optsIn)
    optsIn = struct();
end

opts = default_opts(optsIn);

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

rng(opts.rngSeed);

fprintf('\nLoading feedback epochs:\n%s\n', feedbackFile);
S = load(feedbackFile);

if isfield(S, 'feedback')
    feedback = S.feedback;
    X_feedback = feedback.X;
    y_feedback = double(feedback.y(:));
    if isfield(feedback, 'w')
        w_feedback = double(feedback.w(:));
    else
        w_feedback = ones(size(y_feedback));
    end
    if isfield(feedback, 'T') && istable(feedback.T)
        Tfeedback = feedback.T;
    elseif isfield(S, 'Tfeedback') && istable(S.Tfeedback)
        Tfeedback = S.Tfeedback;
    else
        Tfeedback = table();
    end
else
    X_feedback = S.X_feedback;
    y_feedback = double(S.y_feedback(:));
    if isfield(S, 'w_feedback')
        w_feedback = double(S.w_feedback(:));
    else
        w_feedback = ones(size(y_feedback));
    end
    if isfield(S, 'Tfeedback') && istable(S.Tfeedback)
        Tfeedback = S.Tfeedback;
    else
        Tfeedback = table();
    end
    feedback = struct();
end

if isfield(feedback, 'Fs'), FsModel = feedback.Fs; elseif isfield(S, 'datasetFile'), FsModel = []; else, FsModel = []; end
if isfield(feedback, 'C'), Cmodel = feedback.C; else, Cmodel = size(X_feedback,2); end
if isfield(feedback, 'Tsamples'), Tmodel = feedback.Tsamples; else, Tmodel = size(X_feedback,3); end
if isfield(feedback, 'nPre'), nPre = feedback.nPre; else, nPre = round(0.250 * FsModel); end
if isfield(feedback, 'nPost'), nPost = feedback.nPost; else, nPost = Tmodel - nPre - 1; end
if isfield(feedback, 'mu'), mu = single(feedback.mu(:)); elseif isfield(S, 'feedback') && isfield(S.feedback,'mu'), mu = single(S.feedback.mu(:)); else, error('Missing mu in feedback file.'); end
if isfield(feedback, 'sig'), sig = single(feedback.sig(:)); elseif isfield(S, 'feedback') && isfield(S.feedback,'sig'), sig = single(S.feedback.sig(:)); else, error('Missing sig in feedback file.'); end
if isempty(FsModel)
    if isfield(feedback, 'datasetFile')
        FsModel = read_fs_from_dataset(feedback.datasetFile);
    elseif isfield(S, 'datasetFile')
        FsModel = read_fs_from_dataset(S.datasetFile);
    else
        error('Cannot determine FsModel.');
    end
end

mu = single(mu(:));
sig = single(sig(:));
sig(sig == 0 | isnan(sig)) = 1;
mu(isnan(mu)) = 0;

fprintf('Existing feedback: N=%d | spike=%d | no-spike=%d\n', ...
    numel(y_feedback), sum(y_feedback==1), sum(y_feedback==0));
fprintf('Existing weighted: spike=%.1f | no-spike=%.1f\n', ...
    sum(w_feedback(y_feedback==1)), sum(w_feedback(y_feedback==0)));

if isempty(Tfeedback) || ~ismember('rawFile', Tfeedback.Properties.VariableNames)
    error('Feedback table must contain rawFile to sample background from the same recordings.');
end

nSpike = sum(y_feedback == 1);
nNoSpike = sum(y_feedback == 0);
nNeed = max(0, ceil(opts.targetNoSpikeToSpikeRatio * nSpike) - nNoSpike);
if isfinite(opts.maxTotalBackground)
    nNeed = min(nNeed, opts.maxTotalBackground);
end

fprintf('\nBackground target: add up to %d no-spike epochs (target no-spike:spike %.2f:1)\n', ...
    nNeed, opts.targetNoSpikeToSpikeRatio);

if nNeed <= 0
    warning('No background epochs needed by current target. Saving unchanged copy.');
    save_augmented(feedback, X_feedback, y_feedback, w_feedback, Tfeedback, table(), [], feedbackFile, outFile, opts);
    return;
end

rawList = unique(string(Tfeedback.rawFile));
rawList = rawList(rawList ~= "" & ~ismissing(rawList));
if isempty(rawList)
    error('No valid rawFile values found in feedback table.');
end

rawCounts = zeros(numel(rawList),1);
for rr = 1:numel(rawList)
    rawCounts(rr) = sum(string(Tfeedback.rawFile) == rawList(rr));
end
rawQuota = allocate_quota(nNeed, rawCounts, opts.maxBackgroundPerRaw);

Xbg_cells = {};
ybg_cells = {};
wbg_cells = {};
Tbg_cells = {};
centerBg_cells = {};

for rr = 1:numel(rawList)
    rawFile = char(rawList(rr));
    nThis = rawQuota(rr);
    if nThis <= 0, continue; end

    Traw = Tfeedback(string(Tfeedback.rawFile) == rawList(rr), :);
    fprintf('\n[%d/%d] %s\n', rr, numel(rawList), rawFile);
    fprintf('Requested background epochs: %d\n', nThis);

    if ~isfile(rawFile)
        warning('Raw file missing, skipping: %s', rawFile);
        continue;
    end

    opts6 = get_opts6_for_rows(Traw, opts);
    [dataMat, chanLabels, FsData] = load_continuous_meg(rawFile, FsModel, opts6, opts);
    dataMat = single(dataMat);

    if size(dataMat,1) < Cmodel
        warning('Raw data has %d MEG channels but model expects %d. Skipping.', size(dataMat,1), Cmodel);
        continue;
    end
    dataMat = dataMat(1:Cmodel,:);

    eventCenters = collect_exclusion_centers(Traw);
    eventCenters = eventCenters(isfinite(eventCenters));
    eventCenters = unique(round(eventCenters(:)));

    centers = sample_background_centers(size(dataMat,2), nPre, nPost, FsData, eventCenters, opts);
    if numel(centers) > nThis
        centers = centers(1:nThis);
    end

    fprintf('Known exclusion centers: %d | sampled background: %d\n', numel(eventCenters), numel(centers));

    if isempty(centers)
        continue;
    end

    [X_i, T_i] = extract_background_epochs(rawFile, centers, dataMat, mu, sig, nPre, nPost, Cmodel, Tmodel, Tfeedback, opts, chanLabels);
    Xbg_cells{end+1,1} = X_i; %#ok<AGROW>
    ybg_cells{end+1,1} = zeros(size(X_i,1),1); %#ok<AGROW>
    wbg_cells{end+1,1} = repmat(opts.backgroundWeight, size(X_i,1), 1); %#ok<AGROW>
    Tbg_cells{end+1,1} = T_i; %#ok<AGROW>
    centerBg_cells{end+1,1} = centers(:); %#ok<AGROW>
end

if isempty(Xbg_cells)
    warning('No background epochs were sampled. Saving unchanged copy.');
    Tbackground = table();
    centerBackground = [];
    X_background = zeros(0, Cmodel, Tmodel, 'single');
    y_background = zeros(0,1);
    w_background = zeros(0,1);
else
    X_background = cat(1, Xbg_cells{:});
    y_background = cat(1, ybg_cells{:});
    w_background = cat(1, wbg_cells{:});
    Tbackground = vertcat(Tbg_cells{:});
    centerBackground = vertcat(centerBg_cells{:});
end

X_aug = cat(1, X_feedback, X_background);
y_aug = [y_feedback; y_background];
w_aug = [w_feedback; w_background];
T_aug = append_feedback_tables(Tfeedback, Tbackground);
centerSampleLocal = get_existing_centers(S, feedback, Tfeedback);
centerSampleLocal_aug = [centerSampleLocal(:); centerBackground(:)];

fprintf('\nAugmented feedback: N=%d | spike=%d | no-spike=%d\n', ...
    numel(y_aug), sum(y_aug==1), sum(y_aug==0));
fprintf('Augmented weighted: spike=%.1f | no-spike=%.1f\n', ...
    sum(w_aug(y_aug==1)), sum(w_aug(y_aug==0)));

save_augmented(feedback, X_aug, y_aug, w_aug, T_aug, Tbackground, centerSampleLocal_aug, feedbackFile, outFile, opts, ...
    X_background, y_background, w_background, centerBackground);
end

%% ======================== Helpers =======================================

function opts = default_opts(optsIn)
opts = struct();
opts.ftRoot  = '/data/MEG/meg_tools/fieldtrip/fieldtrip_2022';
opts.mneRoot = '/MEG_data/MEG_Tools/mne';
opts.targetNoSpikeToSpikeRatio = 1.0;
opts.maxBackgroundPerRaw = 100;
opts.maxTotalBackground = inf;
opts.backgroundWeight = 0.25;
opts.excludeSec = 1.0;
opts.minBackgroundSeparationSec = 0.5;
opts.matchStep6Preprocessing = true;
opts.defaultUseBandpass = true;
opts.defaultBpFreq = [5 50];
opts.defaultBpOrder = 4;
opts.rngSeed = 3;

f = fieldnames(optsIn);
for ii = 1:numel(f)
    opts.(f{ii}) = optsIn.(f{ii});
end
end

function quota = allocate_quota(nNeed, rawCounts, maxPerRaw)
quota = zeros(size(rawCounts));
if nNeed <= 0 || sum(rawCounts) == 0, return; end
rawFrac = rawCounts ./ sum(rawCounts);
quota = floor(nNeed .* rawFrac);
quota = min(quota, maxPerRaw);
remaining = nNeed - sum(quota);
[~, ord] = sort(rawCounts, 'descend');
while remaining > 0
    changed = false;
    for kk = 1:numel(ord)
        ii = ord(kk);
        if quota(ii) < maxPerRaw
            quota(ii) = quota(ii) + 1;
            remaining = remaining - 1;
            changed = true;
            if remaining <= 0, break; end
        end
    end
    if ~changed, break; end
end
end

function opts6 = get_opts6_for_rows(Traw, opts)
opts6 = struct();
opts6.useBandpass = opts.defaultUseBandpass;
opts6.bpFreq = opts.defaultBpFreq;
opts6.bpOrder = opts.defaultBpOrder;
opts6.downsample = true;

candidateCols = {'sourceAutofeedbackFile','sourceStep6File'};
for cc = 1:numel(candidateCols)
    nm = candidateCols{cc};
    if ~ismember(nm, Traw.Properties.VariableNames), continue; end
    vals = unique(string(Traw.(nm)));
    vals = vals(vals ~= "" & ~ismissing(vals));
    for ii = 1:numel(vals)
        f = char(vals(ii));
        if ~isfile(f), continue; end
        try
            S = load(f, 'opts6', 'opts');
            if isfield(S, 'opts6') && isstruct(S.opts6)
                opts6 = merge_struct(opts6, S.opts6);
                return;
            elseif isfield(S, 'opts') && isstruct(S.opts)
                opts6 = merge_struct(opts6, S.opts);
                return;
            end
        catch
        end
    end
end
end

function A = merge_struct(A, B)
f = fieldnames(B);
for ii = 1:numel(f)
    A.(f{ii}) = B.(f{ii});
end
end

function [dataMat, chanLabels, Fs] = load_continuous_meg(rawFile, FsModel, opts6, opts)
cfg = [];
cfg.dataset = rawFile;
cfg.continuous = 'yes';
cfg.channel = 'MEG';

if opts.matchStep6Preprocessing && isfield(opts6, 'useBandpass') && opts6.useBandpass
    fprintf('Applying background extraction bandpass %.1f-%.1f Hz...\n', opts6.bpFreq(1), opts6.bpFreq(2));
    cfg.bpfilter = 'yes';
    cfg.bpfreq = opts6.bpFreq;
    cfg.bpfilttype = 'but';
    if isfield(opts6, 'bpOrder'), cfg.bpfiltord = opts6.bpOrder; else, cfg.bpfiltord = 4; end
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
end

function centers = collect_exclusion_centers(Traw)
centers = [];
cols = {'centerSampleLocal_feedback','eventSampleLocal','refinedSampleLocal','modelCenterSampleLocal'};
for cc = 1:numel(cols)
    nm = cols{cc};
    if ismember(nm, Traw.Properties.VariableNames)
        vals = double(Traw.(nm));
        centers = [centers; vals(:)]; %#ok<AGROW>
    end
end

matCols = {'sourceStep6File','sourceAutofeedbackFile'};
for cc = 1:numel(matCols)
    nm = matCols{cc};
    if ~ismember(nm, Traw.Properties.VariableNames), continue; end
    files = unique(string(Traw.(nm)));
    files = files(files ~= "" & ~ismissing(files));
    for ii = 1:numel(files)
        centers = [centers; read_centers_from_mat(char(files(ii)))]; %#ok<AGROW>
    end
end
centers = centers(isfinite(centers));
end

function centers = read_centers_from_mat(matFile)
centers = [];
if ~isfile(matFile), return; end
try
    S = load(matFile, 'eventSampleLocal', 'centerSampleLocal', 'Tfull', 'Tfeedback', 'Treviewed');
    if isfield(S, 'eventSampleLocal')
        centers = [centers; double(S.eventSampleLocal(:))];
    end
    if isfield(S, 'centerSampleLocal')
        centers = [centers; double(S.centerSampleLocal(:))];
    end
    tableNames = {'Tfull','Tfeedback','Treviewed'};
    for tt = 1:numel(tableNames)
        tn = tableNames{tt};
        if ~isfield(S, tn) || ~istable(S.(tn)), continue; end
        T = S.(tn);
        cols = {'centerSampleLocal_feedback','eventSampleLocal','refinedSampleLocal','modelCenterSampleLocal'};
        for cc = 1:numel(cols)
            nm = cols{cc};
            if ismember(nm, T.Properties.VariableNames)
                centers = [centers; double(T.(nm)(:))]; %#ok<AGROW>
            end
        end
    end
catch
    centers = [];
end
centers = centers(isfinite(centers));
end

function centers = sample_background_centers(Nsample, nPre, nPost, Fs, eventCenters, opts)
firstCenter = nPre + 1;
lastCenter = Nsample - nPost;
if lastCenter < firstCenter
    centers = [];
    return;
end

valid = true(Nsample,1);
valid(1:firstCenter-1) = false;
valid(lastCenter+1:end) = false;

excludeSamp = round(opts.excludeSec * Fs);
for ii = 1:numel(eventCenters)
    c = round(eventCenters(ii));
    a = max(1, c - excludeSamp);
    b = min(Nsample, c + excludeSamp);
    valid(a:b) = false;
end

cand = find(valid);
cand = cand(randperm(numel(cand)));
minSep = round(opts.minBackgroundSeparationSec * Fs);
chosen = zeros(0,1);
for ii = 1:numel(cand)
    c = cand(ii);
    if isempty(chosen) || all(abs(chosen - c) >= minSep)
        chosen(end+1,1) = c; %#ok<AGROW>
    end
end
centers = chosen;
end

function [X_i, T_i] = extract_background_epochs(rawFile, centers, dataMat, mu, sig, nPre, nPost, Cmodel, Tmodel, Ttemplate, opts, chanLabels)
N = numel(centers);
X_i = zeros(N, Cmodel, Tmodel, 'single');
for ii = 1:N
    c = centers(ii);
    idx = (c-nPre):(c+nPost);
    x = single(dataMat(1:Cmodel, idx));
    x = bsxfun(@rdivide, bsxfun(@minus, x, mu(1:Cmodel)), sig(1:Cmodel));
    X_i(ii,:,:) = reshape(x, [1 Cmodel Tmodel]);
end

T_i = make_empty_like(Ttemplate, N);
T_i.rawFile = repmat(string(rawFile), N, 1);
T_i = set_if_var(T_i, 'eventSampleLocal', centers(:));
T_i = set_if_var(T_i, 'centerSampleLocal_feedback', centers(:));
T_i = set_if_var(T_i, 'trainLabel', zeros(N,1));
T_i = set_if_var(T_i, 'trainWeight', repmat(opts.backgroundWeight, N, 1));
T_i = set_if_var(T_i, 'feedbackLabel', zeros(N,1));
T_i = set_if_var(T_i, 'feedbackWeightEpoch', repmat(opts.backgroundWeight, N, 1));
T_i = set_if_var(T_i, 'reviewLabel', zeros(N,1));
T_i = set_if_var(T_i, 'pseudoLabel', repmat("random-background", N, 1));
T_i = set_if_var(T_i, 'autoFeedbackLabel', repmat("random-background", N, 1));
T_i = set_if_var(T_i, 'sourceType', repmat("random-background", N, 1));
T_i = set_if_var(T_i, 'sourceAutofeedbackFile', repmat("", N, 1));
T_i = set_if_var(T_i, 'sourceStep6File', repmat("", N, 1));
if ismember('chanLabels', T_i.Properties.VariableNames)
    T_i.chanLabels = repmat({chanLabels}, N, 1);
end
end

function T = set_if_var(T, nm, val)
if ismember(nm, T.Properties.VariableNames)
    T.(nm) = val;
end
end

function T = make_empty_like(Ttemplate, N)
if isempty(Ttemplate) || height(Ttemplate) == 0
    T = table();
    T.rawFile = strings(N,1);
    T.eventSampleLocal = nan(N,1);
    T.centerSampleLocal_feedback = nan(N,1);
    T.trainLabel = nan(N,1);
    T.trainWeight = nan(N,1);
    T.feedbackLabel = nan(N,1);
    T.feedbackWeightEpoch = nan(N,1);
    T.sourceType = strings(N,1);
    return;
end

% Create an N-row table first; assigning N-row columns to a 0-row table
% fails in older MATLAB versions.
T = repmat(Ttemplate(1,:), N, 1);
for vv = 1:numel(T.Properties.VariableNames)
    nm = T.Properties.VariableNames{vv};
    col = Ttemplate.(nm);
    T.(nm) = default_column_like(col, N);
end
end

function colOut = default_column_like(col, N)
if isnumeric(col)
    sz = size(col);
    sz(1) = N;
    colOut = nan(sz);
elseif islogical(col)
    sz = size(col);
    sz(1) = N;
    colOut = false(sz);
elseif isstring(col)
    sz = size(col);
    sz(1) = N;
    colOut = strings(sz);
elseif iscell(col)
    sz = size(col);
    sz(1) = N;
    colOut = cell(sz);
    colOut(:) = {''};
elseif iscategorical(col)
    colOut = categorical(repmat({''}, N, 1));
else
    colOut = cell(N, 1);
    colOut(:) = {''};
end
end

function T_aug = append_feedback_tables(Tfeedback, Tbackground)
if isempty(Tbackground)
    T_aug = Tfeedback;
    return;
end
T_aug = [Tfeedback; Tbackground];
end

function centerSampleLocal = get_existing_centers(S, feedback, Tfeedback)
if isfield(feedback, 'centerSampleLocal')
    centerSampleLocal = feedback.centerSampleLocal(:);
elseif isfield(S, 'centerSampleLocal')
    centerSampleLocal = S.centerSampleLocal(:);
elseif ismember('centerSampleLocal_feedback', Tfeedback.Properties.VariableNames)
    centerSampleLocal = Tfeedback.centerSampleLocal_feedback(:);
elseif ismember('eventSampleLocal', Tfeedback.Properties.VariableNames)
    centerSampleLocal = Tfeedback.eventSampleLocal(:);
else
    centerSampleLocal = nan(height(Tfeedback),1);
end
end

function save_augmented(feedback, X_aug, y_aug, w_aug, T_aug, Tbackground, centerSampleLocal_aug, feedbackFile, outFile, opts, varargin)
feedback.X = X_aug;
feedback.y = y_aug;
feedback.w = w_aug;
feedback.T = T_aug;
feedback.centerSampleLocal = centerSampleLocal_aug;
feedback.backgroundT = Tbackground;
feedback.backgroundSourceFile = feedbackFile;
feedback.backgroundOpts = opts;
feedback.created_plus_background = datestr(now);

X_feedback = X_aug; 
y_feedback = y_aug; 
w_feedback = w_aug; 
Tfeedback = T_aug; 
centerSampleLocal = centerSampleLocal_aug; 
opts_background = opts; 
sourceFeedbackFile = feedbackFile; 

X_background = []; y_background = []; w_background = []; centerBackground = [];
if numel(varargin) >= 4
    X_background = varargin{1}; 
    y_background = varargin{2}; 
    w_background = varargin{3}; 
    centerBackground = varargin{4}; 
end

outDir = fileparts(outFile);
if ~isempty(outDir) && ~exist(outDir, 'dir')
    mkdir(outDir);
end

save(outFile, 'feedback', 'X_feedback', 'y_feedback', 'w_feedback', 'Tfeedback', ...
    'centerSampleLocal', 'Tbackground', 'X_background', 'y_background', ...
    'w_background', 'centerBackground', 'opts_background', 'sourceFeedbackFile', '-v7.3');

fprintf('\nSaved augmented feedback epochs:\n%s\n', outFile);
end

function Fs = read_fs_from_dataset(datasetFile)
info = whos('-file', datasetFile);
names = {info.name};
if ismember('Fs', names)
    S = load(datasetFile, 'Fs'); Fs = S.Fs;
elseif ismember('FsModel', names)
    S = load(datasetFile, 'FsModel'); Fs = S.FsModel;
elseif ismember('dataset', names)
    S = load(datasetFile, 'dataset'); Fs = S.dataset.Fs;
else
    error('Cannot determine Fs from dataset file: %s', datasetFile);
end
end