function outMat = Step6_Run_Model_On_One_Raw(rawFile, modelFile, outDir, optsIn)
%% ------------------------------------------------------------------------
% Step6_Run_Model_On_One_Raw.m
%
% Run a trained spike/no-spike model on one continuous raw FIF file and save
% a Step6-style candidate MAT that Step7a can review.
%
% Usage:
%   outMat = Step6_Run_Model_On_One_Raw(rawFile, modelFile, outDir)
%   outMat = Step6_Run_Model_On_One_Raw(rawFile, modelFile, outDir, opts)
%
% Required output variables for Step7a:
%   Tfull, opts, FsModel, rawFile
% -------------------------------------------------------------------------

if nargin < 1 || isempty(rawFile)
    [f,p] = uigetfile({'*.fif;*.fif.gz','FIF files (*.fif, *.fif.gz)'; '*.*','All files'}, 'Choose raw FIF file');
    if isequal(f,0), outMat = ''; return; end
    rawFile = fullfile(p,f);
end

if nargin < 2 || isempty(modelFile)
    [f,p] = uigetfile({'*.mat','MAT model files (*.mat)'}, 'Choose trained model MAT file');
    if isequal(f,0), outMat = ''; return; end
    modelFile = fullfile(p,f);
end

if nargin < 3 || isempty(outDir)
    outDir = uigetdir(fileparts(rawFile), 'Choose Step6 output folder');
    if isequal(outDir,0), outMat = ''; return; end
end

if nargin < 4 || isempty(optsIn)
    optsIn = struct();
end

opts = default_opts(optsIn);
opts.rawFile = rawFile;
opts.modelFile = modelFile;
opts.step6OutDir = outDir;
opts.outDir = outDir;

if ~isfolder(outDir)
    mkdir(outDir);
end

fprintf('\nStep6_Run_Model_On_One_Raw\n');
fprintf('Raw FIF:\n%s\n', rawFile);
fprintf('Model:\n%s\n', modelFile);
fprintf('Output folder:\n%s\n', outDir);
fprintf('Probability threshold: %.3f\n', opts.probThreshold);

%% ------------------------- Load model/dataset ----------------------------
[M, net] = load_trained_model(modelFile);
datasetFile = determine_dataset_file(M, opts);
opts.datasetFile = datasetFile;

[mu, sig, FsModel, Cmodel, Tmodel] = load_dataset_norm_and_size(datasetFile);
mu = single(mu(:));
sig = single(sig(:));
sig(sig == 0 | isnan(sig)) = 1;
mu(isnan(mu)) = 0;

opts.fsTarget = FsModel;
opts.downsample = true;
opts.Tmodel = Tmodel;
opts.Cmodel = Cmodel;

nPre = round(abs(opts.winSec(1)) * FsModel);
nPostFromWin = round(abs(opts.winSec(2)) * FsModel);
if nPre + nPostFromWin + 1 ~= Tmodel
    nPost = Tmodel - nPre - 1;
    opts.winSec = [-nPre/FsModel, nPost/FsModel];
else
    nPost = nPostFromWin;
end

fprintf('Dataset/model: C=%d | T=%d | FsModel=%.3f Hz | window %.3f to %.3f sec\n', ...
    Cmodel, Tmodel, FsModel, opts.winSec(1), opts.winSec(2));

%% ------------------------- Load raw data ---------------------------------
[dataMat, chanLabels, FsData, hdrInfo] = load_continuous_meg(rawFile, FsModel, opts);

if size(dataMat,1) < Cmodel
    error('Loaded only %d MEG channels, but model expects %d channels.', size(dataMat,1), Cmodel);
end

if abs(FsData - FsModel) > 1e-6
    warning('Loaded Fs %.3f differs from model Fs %.3f. Continuing with loaded Fs.', FsData, FsModel);
    FsModel = FsData;
end

Nsample = size(dataMat,2);
firstCenter = nPre + 1;
lastCenter = Nsample - nPost;
strideSamp = max(1, round(opts.scanStrideSec * FsModel));

% Optional interval scan, in seconds relative to the loaded/resampled data.
tStartSec = opts.tStartSec;
tEndSec = opts.tEndSec;
if isempty(tStartSec), tStartSec = nan; end
if isempty(tEndSec), tEndSec = nan; end
if isfinite(tStartSec)
    firstCenter = max(firstCenter, floor(tStartSec * FsModel) + 1);
end
if isfinite(tEndSec)
    lastCenter = min(lastCenter, floor(tEndSec * FsModel) + 1);
end
if isfinite(tStartSec) && isfinite(tEndSec) && tEndSec <= tStartSec
    error('Invalid interval: tEndSec %.3f must be greater than tStartSec %.3f.', tEndSec, tStartSec);
end
opts.scanFirstCenterSampleLocal = firstCenter;
opts.scanLastCenterSampleLocal = lastCenter;
opts.scanActualStartSec = (double(firstCenter)-1) ./ FsModel;
opts.scanActualEndSec = (double(lastCenter)-1) ./ FsModel;

centers = (firstCenter:strideSamp:lastCenter)';

if isempty(centers)
    error('No valid model windows in requested interval. Samples=%d, required=%d, interval %.3f-%.3f sec.', ...
        Nsample, Tmodel, opts.scanActualStartSec, opts.scanActualEndSec);
end

fprintf('Scanning %d windows with stride %.3f sec | interval %.3f-%.3f sec...\n', ...
    numel(centers), strideSamp/FsModel, opts.scanActualStartSec, opts.scanActualEndSec);
if isfield(opts, 'refineToGfpPeak') && opts.refineToGfpPeak
    fprintf('Refine to local GFP peak: ON | window +/- %.3f sec | eventTimeSec corrected=%d\n', ...
        opts.refineWinSec, double(opts.useRefinedTimeForEvent));
end

%% ------------------------- Predict --------------------------------------
pSpikeAll = predict_centers(net, dataMat, centers, nPre, nPost, Cmodel, Tmodel, mu, sig, opts);

%% ------------------------- Candidate selection ---------------------------
keep = find(pSpikeAll >= opts.probThreshold);

fprintf('Raw threshold crossings: %d / %d\n', numel(keep), numel(centers));

if isempty(keep)
    selected = [];
else
    selected = nonmax_suppress_candidates(centers(keep), pSpikeAll(keep), round(opts.minSeparationSec * FsModel));
end

fprintf('Candidates after merge: %d\n', numel(selected));

Tfull = make_candidate_table(selected, centers, pSpikeAll, dataMat, mu, sig, FsModel, hdrInfo, opts);
Tfull = add_step6_metadata_columns(Tfull, rawFile, modelFile, opts);

%% ------------------------- Save -----------------------------------------
rawBase = clean_raw_base(rawFile);
thrTag = sprintf('gt%d', round(opts.probThreshold * 100));
if opts.useBandpass
    bpTag = sprintf('_bp%d_%d', round(opts.bpFreq(1)), round(opts.bpFreq(2)));
else
    bpTag = '';
end
intervalTag = '';
if isfinite(opts.tStartSec) || isfinite(opts.tEndSec)
    if isfinite(opts.tStartSec), t0 = opts.tStartSec; else, t0 = 0; end
    if isfinite(opts.tEndSec), t1 = opts.tEndSec; else, t1 = opts.scanActualEndSec; end
    intervalTag = sprintf('_t%s_%s', format_time_tag(t0), format_time_tag(t1));
end
outBase = sprintf('%s_model_candidates_%s%s%s_refined_full', rawBase, thrTag, bpTag, intervalTag);
outMat = fullfile(outDir, [outBase '.mat']);
outCsv = fullfile(outDir, [outBase '.csv']);

FsData = FsModel; 
FsModel = FsModel; 
rawFile = rawFile; 
modelFile = modelFile; 
chanLabels = chanLabels; 
hdrInfo = hdrInfo; 

save(outMat, 'Tfull', 'opts', 'FsModel', 'FsData', 'rawFile', 'modelFile', 'chanLabels', 'hdrInfo', '-v7.3');
writetable(Tfull, outCsv);

fprintf('\nSaved Step6 candidate MAT:\n%s\n', outMat);
fprintf('Saved CSV:\n%s\n', outCsv);
end

function opts = default_opts(optsIn)
opts = struct();
opts.probThreshold = 0.75;
opts.winSec = [-0.250 0.500];
opts.scanStrideSec = 0.025;
opts.minSeparationSec = 0.150;
opts.useBandpass = true;
opts.bpFreq = [5 50];
opts.bpOrder = 4;
opts.applySoftmaxToOutput = false;
opts.miniBatchSize = 256;
opts.datasetFileOverride = '';
opts.reviewLoadChannels = 'MEG';
opts.tStartSec = nan;
opts.tEndSec = nan;
opts.refineToGfpPeak = false;
opts.refineWinSec = 0.150;
opts.useRefinedTimeForEvent = false;
opts.refineMetric = 'global_gfp';
opts.deduplicateRefinedEvents = true;
opts.duplicateTimeToleranceSec = 0.005;

f = fieldnames(optsIn);
for ii = 1:numel(f)
    opts.(f{ii}) = optsIn.(f{ii});
end
end

function [M, net] = load_trained_model(modelFile)
if ~isfile(modelFile)
    error('Model file not found:\n%s', modelFile);
end
M = load(modelFile);
if isfield(M, 'bestNet')
    net = M.bestNet;
elseif isfield(M, 'net')
    net = M.net;
else
    error('Model file does not contain bestNet or net.');
end
end

function datasetFile = determine_dataset_file(M, opts)
if isfield(opts, 'datasetFileOverride') && ~isempty(opts.datasetFileOverride)
    datasetFile = char(opts.datasetFileOverride);
elseif isfield(M, 'datasetFile') && ~isempty(M.datasetFile)
    datasetFile = char(M.datasetFile);
else
    error('Could not determine datasetFile from model. Set opts.datasetFileOverride.');
end

if isfile(datasetFile)
    return;
end

oldDatasetFile = datasetFile;
[~, datasetBase, datasetExt] = fileparts(oldDatasetFile);
datasetName = [datasetBase datasetExt];
searchDirs = {};

if isfield(opts, 'modelFile') && ~isempty(opts.modelFile)
    searchDirs{end+1} = fileparts(char(opts.modelFile)); 
end
if isfield(opts, 'outDir') && ~isempty(opts.outDir)
    searchDirs{end+1} = char(opts.outDir); 
end
if exist('/data/MEG/Research/SpikeDetection/DL_model', 'dir')
    searchDirs{end+1} = '/data/MEG/Research/SpikeDetection/DL_model'; 
end
if exist('/data/MEG/Research/SpikeDetection/DL_modeloutput', 'dir')
    searchDirs{end+1} = '/data/MEG/Research/SpikeDetection/DL_modeloutput'; 
end
searchDirs{end+1} = pwd;
searchDirs = unique(searchDirs, 'stable');

for ii = 1:numel(searchDirs)
    cand = fullfile(searchDirs{ii}, datasetName);
    if isfile(cand)
        datasetFile = cand;
        warning('Model datasetFile path was stale. Using matching dataset instead:\n  old: %s\n  new: %s', oldDatasetFile, datasetFile);
        return;
    end
end

% Common fallback for this pipeline when the model was copied from another server.
fallbacks = { ...
    '/data/MEG/Research/SpikeDetection/DL_model/dataset_DL_ready_win_m250_p500_bp5_50.mat', ...
    '/data/MEG/Research/SpikeDetection/DL_model/dataset_DL_ready_candidateRejected_win_m250_p500_bp5_50.mat'};
for ii = 1:numel(fallbacks)
    if isfile(fallbacks{ii})
        datasetFile = fallbacks{ii};
        warning('Model datasetFile path was stale. Using fallback dataset instead:\n  old: %s\n  new: %s', oldDatasetFile, datasetFile);
        return;
    end
end

error(['Dataset file not found:\n%s\n\n' ...
    'Because this model was copied from another server, either copy the dataset MAT to that path, ' ...
    'or set opts.datasetFileOverride to the local dataset MAT.'], oldDatasetFile);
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

function [dataMat, chanLabels, Fs, hdrInfo] = load_continuous_meg(rawFile, FsModel, opts)
if ~isfile(rawFile)
    error('Raw FIF file not found:\n%s', rawFile);
end

hdr = ft_read_header(rawFile);
hdrInfo = struct();
hdrInfo.Fs = hdr.Fs;
try, hdrInfo.first_samp = double(hdr.orig.raw.first_samp); catch, hdrInfo.first_samp = 0; end
try, hdrInfo.sfreq = double(hdr.orig.sfreq); catch, hdrInfo.sfreq = hdr.Fs; end

cfg = [];
cfg.dataset = rawFile;
cfg.continuous = 'yes';
cfg.channel = 'MEG';

if opts.useBandpass
    fprintf('Applying bandpass %.1f-%.1f Hz...\n', opts.bpFreq(1), opts.bpFreq(2));
    cfg.bpfilter = 'yes';
    cfg.bpfreq = opts.bpFreq;
    cfg.bpfilttype = 'but';
    cfg.bpfiltord = opts.bpOrder;
    cfg.bpfiltdir = 'twopass';
end

data = ft_preprocessing(cfg);

if ~isempty(FsModel) && abs(data.fsample - FsModel) > 1e-6
    fprintf('Resampling continuous data %.3f -> %.3f Hz...\n', data.fsample, FsModel);
    cfgRs = [];
    cfgRs.resamplefs = FsModel;
    cfgRs.detrend = 'no';
    data = ft_resampledata(cfgRs, data);
end

Fs = data.fsample;
dataMat = single(data.trial{1});
chanLabels = data.label(:);
end

function pSpikeAll = predict_centers(net, dataMat, centers, nPre, nPost, Cmodel, Tmodel, mu, sig, opts)
N = numel(centers);
pSpikeAll = nan(N,1);
useGPU = local_can_use_gpu();
fprintf('Use GPU: %d\n', useGPU);

for s = 1:opts.miniBatchSize:N
    e = min(s + opts.miniBatchSize - 1, N);
    idx = s:e;
    X = zeros(numel(idx), Cmodel, Tmodel, 'single');

    for jj = 1:numel(idx)
        c = centers(idx(jj));
        win = (c-nPre):(c+nPost);
        Xi = dataMat(1:Cmodel, win);
        Xi = bsxfun(@rdivide, bsxfun(@minus, Xi, mu(1:Cmodel)), sig(1:Cmodel));
        X(jj,:,:) = reshape(single(Xi), [1 Cmodel Tmodel]);
    end

    dlX = make_dlX_for_model(net, X, useGPU);
    dlY = predict(net, dlX);
    P = gather(extractdata(dlY));
    P = probabilities_from_output(P, opts.applySoftmaxToOutput);

    if size(P,1) == 2
        pSpikeAll(idx) = P(2,:)';
    elseif size(P,2) == 2
        pSpikeAll(idx) = P(:,2);
    else
        error('Unexpected model output size: [%s]', num2str(size(P)));
    end

    if mod(e, opts.miniBatchSize * 20) == 0 || e == N
        fprintf('  predicted %d / %d\n', e, N);
    end
end
end

function dlX = make_dlX_for_model(net, X, useGPU)
inputLayer = net.Layers(1);
inputClass = class(inputLayer);
B = size(X,1);

if contains(inputClass, 'ImageInputLayer')
    X = reshape(single(X), [B size(X,2) size(X,3) 1]);
    X = permute(X, [2 3 4 1]);
    dlX = dlarray(X, 'SSCB');
elseif contains(inputClass, 'SequenceInputLayer')
    X = permute(single(X), [2 3 1]);
    dlX = dlarray(X, 'CTB');
else
    error('Unsupported input layer type: %s', inputClass);
end

if useGPU
    dlX = gpuArray(dlX);
end
end

function P = probabilities_from_output(P, forceSoftmax)
if size(P,1) == 2
    classDim = 1;
elseif size(P,2) == 2
    classDim = 2;
else
    error('Unexpected model output size: [%s]', num2str(size(P)));
end

if classDim == 1
    needsSoftmax = forceSoftmax || any(P(:) < 0) || any(P(:) > 1) || max(abs(sum(P,1) - 1)) > 1e-3;
    if needsSoftmax
        P = exp(bsxfun(@minus, P, max(P, [], 1)));
        P = bsxfun(@rdivide, P, sum(P, 1) + eps);
    end
else
    needsSoftmax = forceSoftmax || any(P(:) < 0) || any(P(:) > 1) || max(abs(sum(P,2) - 1)) > 1e-3;
    if needsSoftmax
        P = exp(bsxfun(@minus, P, max(P, [], 2)));
        P = bsxfun(@rdivide, P, sum(P, 2) + eps);
    end
end
end

function selected = nonmax_suppress_candidates(candCenters, candProb, minSepSamp)
[~, ord] = sort(candProb(:), 'descend');
chosen = false(numel(candCenters),1);
blocked = false(numel(candCenters),1);

for kk = 1:numel(ord)
    ii = ord(kk);
    if blocked(ii), continue; end
    chosen(ii) = true;
    blocked = blocked | abs(candCenters - candCenters(ii)) <= minSepSamp;
end

selected = sort(find(chosen));
end

function Tfull = make_candidate_table(selectedIdxInKeep, centers, pSpikeAll, dataMat, mu, sig, Fs, hdrInfo, opts)
if isempty(selectedIdxInKeep)
    Tfull = table();
    Tfull.idx = zeros(0,1);
    Tfull.refinedSampleLocal = zeros(0,1);
    Tfull.modelCenterSampleLocal = zeros(0,1);
    Tfull.eventSample = zeros(0,1);
    Tfull.eventTimeSec = zeros(0,1);
    Tfull.probSpike = zeros(0,1);
    Tfull.predictedLabel = zeros(0,1);
    Tfull.gfpPeakSampleLocal = zeros(0,1);
    Tfull.gfpPeakTimeLocalSec = zeros(0,1);
    Tfull.gfpPeakSample = zeros(0,1);
    Tfull.gfpPeakTimeSec = zeros(0,1);
    Tfull.gfpSnapOffsetMs = zeros(0,1);
    Tfull.gfpSnapUsed = false(0,1);
    Tfull.eventTimeSource = cell(0,1);
    return;
end

above = find(pSpikeAll >= opts.probThreshold);
selRows = above(selectedIdxInKeep);
selCenters = centers(selRows);
selProb = pSpikeAll(selRows);

first_samp = hdrInfo.first_samp;
fs_hdr = hdrInfo.sfreq;

refinedSampleLocal = double(selCenters(:));
gfpPeakSampleLocal = refinedSampleLocal;
snapOffsetMs = zeros(numel(selCenters),1);
if isfield(opts, 'refineToGfpPeak') && opts.refineToGfpPeak && ~isempty(selCenters)
    refineWinSamp = max(1, round(double(opts.refineWinSec) .* Fs));
    Cuse = min([size(dataMat,1), numel(mu), numel(sig)]);
    muUse = single(mu(1:Cuse));
    sigUse = single(sig(1:Cuse));
    sigUse(sigUse == 0 | isnan(sigUse)) = 1;
    for iiRef = 1:numel(selCenters)
        c0 = double(selCenters(iiRef));
        lo = max(1, round(c0 - refineWinSamp));
        hi = min(size(dataMat,2), round(c0 + refineWinSamp));
        if hi <= lo
            continue;
        end
        seg = single(dataMat(1:Cuse, lo:hi));
        seg = bsxfun(@rdivide, bsxfun(@minus, seg, muUse), sigUse);
        gfp = sqrt(mean(seg.^2, 1));
        [~, imax] = max(gfp);
        gfpPeakSampleLocal(iiRef) = lo + imax - 1;
    end
    snapOffsetMs = 1000 .* (double(gfpPeakSampleLocal(:)) - double(selCenters(:))) ./ Fs;
    if isfield(opts, 'useRefinedTimeForEvent') && opts.useRefinedTimeForEvent
        refinedSampleLocal = double(gfpPeakSampleLocal(:));
    end
end

eventSampleAbs = round((double(refinedSampleLocal)-1) ./ Fs .* fs_hdr) + first_samp;
eventTimeSec = double(eventSampleAbs) ./ fs_hdr;

if isfield(opts, 'deduplicateRefinedEvents') && opts.deduplicateRefinedEvents && numel(selCenters) > 1
    tolSamp = max(0, round(double(opts.duplicateTimeToleranceSec) .* Fs));
    keepRows = deduplicate_by_refined_time(refinedSampleLocal, selProb, tolSamp);
    if numel(keepRows) < numel(selCenters)
        fprintf('Removed %d duplicate/near-duplicate snapped event(s) within %.1f ms.\n', ...
            numel(selCenters) - numel(keepRows), 1000 .* double(opts.duplicateTimeToleranceSec));
        selCenters = selCenters(keepRows);
        selProb = selProb(keepRows);
        refinedSampleLocal = refinedSampleLocal(keepRows);
        gfpPeakSampleLocal = gfpPeakSampleLocal(keepRows);
        snapOffsetMs = snapOffsetMs(keepRows);
        eventSampleAbs = eventSampleAbs(keepRows);
        eventTimeSec = eventTimeSec(keepRows);
    end
end

N = numel(selCenters);
Tfull = table();
Tfull.idx = (1:N)';
Tfull.refinedSampleLocal = double(refinedSampleLocal(:));
Tfull.modelCenterSampleLocal = double(selCenters(:));
Tfull.eventSample = double(eventSampleAbs(:));
Tfull.sample = double(eventSampleAbs(:));
Tfull.eventTimeSec = eventTimeSec(:);
Tfull.modelCenterTimeSec = (double(selCenters(:))-1) ./ Fs;
Tfull.gfpPeakSampleLocal = double(gfpPeakSampleLocal(:));
Tfull.gfpPeakTimeLocalSec = (double(gfpPeakSampleLocal(:))-1) ./ Fs;
Tfull.gfpPeakSample = round((double(gfpPeakSampleLocal(:))-1) ./ Fs .* fs_hdr) + first_samp;
Tfull.gfpPeakTimeSec = double(Tfull.gfpPeakSample) ./ fs_hdr;
Tfull.gfpSnapOffsetMs = double(snapOffsetMs(:));
snapUsed = isfield(opts, 'refineToGfpPeak') && opts.refineToGfpPeak && ...
    isfield(opts, 'useRefinedTimeForEvent') && opts.useRefinedTimeForEvent;
Tfull.gfpSnapUsed = repmat(logical(snapUsed), N, 1);
if isfield(opts, 'useRefinedTimeForEvent') && opts.useRefinedTimeForEvent
    Tfull.eventTimeSource = repmat({'gfp_peak'}, N, 1);
else
    Tfull.eventTimeSource = repmat({'model_candidate'}, N, 1);
end
Tfull.eventTimeLocalSec = (double(refinedSampleLocal(:))-1) ./ Fs;
Tfull.probSpike = double(selProb(:));
Tfull.predictedLabel = ones(N,1);
Tfull.modelWindowStartSampleLocal = double(selCenters(:) - round(abs(opts.winSec(1))*Fs));
Tfull.modelWindowEndSampleLocal = double(Tfull.modelWindowStartSampleLocal + opts.Tmodel - 1);
Tfull.reviewLabel = nan(N,1);
Tfull.reviewType = repmat({''}, N, 1);
Tfull.reviewNotes = repmat({''}, N, 1);
end

function keepRows = deduplicate_by_refined_time(refinedSampleLocal, selProb, tolSamp)
refinedSampleLocal = double(refinedSampleLocal(:));
selProb = double(selProb(:));
[~, ord] = sort(selProb, 'descend');
chosen = false(numel(refinedSampleLocal),1);
blocked = false(numel(refinedSampleLocal),1);
for kk = 1:numel(ord)
    ii = ord(kk);
    if blocked(ii), continue; end
    chosen(ii) = true;
    blocked = blocked | abs(refinedSampleLocal - refinedSampleLocal(ii)) <= tolSamp;
end
keepRows = find(chosen);
[~, sortOrd] = sort(refinedSampleLocal(keepRows));
keepRows = keepRows(sortOrd);
end

function Tfull = add_step6_metadata_columns(Tfull, rawFile, modelFile, opts)
N = height(Tfull);
Tfull.rawFile = repmat({rawFile}, N, 1);
Tfull.modelFile = repmat({modelFile}, N, 1);
if isfield(opts, 'datasetFile') && ~isempty(opts.datasetFile)
    Tfull.datasetFile = repmat({opts.datasetFile}, N, 1);
end
if isfield(opts, 'probThreshold') && ~isempty(opts.probThreshold)
    Tfull.probThreshold = repmat(double(opts.probThreshold), N, 1);
end
if isfield(opts, 'tStartSec')
    Tfull.scanRequestedStartSec = repmat(double(opts.tStartSec), N, 1);
end
if isfield(opts, 'tEndSec')
    Tfull.scanRequestedEndSec = repmat(double(opts.tEndSec), N, 1);
end
if isfield(opts, 'scanActualStartSec')
    Tfull.scanActualStartSec = repmat(double(opts.scanActualStartSec), N, 1);
end
if isfield(opts, 'scanActualEndSec')
    Tfull.scanActualEndSec = repmat(double(opts.scanActualEndSec), N, 1);
end
end
function tag = format_time_tag(tSec)
tag = sprintf('%.3f', double(tSec));
tag = strrep(tag, '-', 'm');
tag = strrep(tag, '.', 'p');
end

function rawBase = clean_raw_base(rawFile)
[~, rawBase, ext] = fileparts(rawFile);
if strcmpi(ext, '.gz')
    [~, rawBase] = fileparts(rawBase);
end
rawBase = regexprep(rawBase, '\.fif$', '');
end

function tf = local_can_use_gpu()
tf = false;
try
    tf = canUseGPU;
catch
    try
        tf = gpuDeviceCount > 0;
    catch
        tf = false;
    end
end
end
