function [outMat, inspection] = Run_Model_On_One_Raw(rawFile, modelFile, outDir, optsIn)
%% ------------------------------------------------------------------------
% Run_Model_On_One_Raw.m
%
% Run a trained CNN or feature-only spike/no-spike model on one continuous
% raw FIF file and save a Step6-style candidate MAT that Step7a can review.
% Normalization C uses embedded preprocessing and the training channel order.
%
% Usage:
%   outMat = Run_Model_On_One_Raw(rawFile, modelFile, outDir)
%   outMat = Run_Model_On_One_Raw(rawFile, modelFile, outDir, opts)
%   [~, inspection] = Run_Model_On_One_Raw(rawFile, modelFile, sourceDir, opts)
%     Set inspectOnly=true and supply tStartSec/tEndSec to inspect every score.
%     centerTimeSec is relative to recording start; probSpike is NaN for QC skips.
%     probThreshold is the effective cutoff. sourceDir is optional for inspection.
%     inspectOriginalScan=true replays the normal scan grid, allowing NaN full-run bounds.
%
% Required output variables for Step7a:
%   Tfull, opts, FsModel, rawFile
% -------------------------------------------------------------------------

outMat = '';
inspection = [];
if nargin < 4 || isempty(optsIn)
    optsIn = struct();
end
opts = default_opts(optsIn);
assert(~opts.inspectOriginalScan || opts.inspectOnly, ...
    'SpikeScout:InspectionMode', 'inspectOriginalScan requires inspectOnly=true.');
if opts.inspectOnly
    assert(nargin >= 2 && ~isempty(rawFile) && ~isempty(modelFile), ...
        'SpikeScout:InspectionFiles', 'Supply the raw FIF and trained model for inspection.');
    if ~opts.inspectOriginalScan
        validateattributes(opts.tStartSec, {'numeric'}, {'real','finite','scalar','nonnegative'}, ...
            mfilename, 'tStartSec');
        validateattributes(opts.tEndSec, {'numeric'}, {'real','finite','scalar','>',opts.tStartSec}, ...
            mfilename, 'tEndSec');
    end
end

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
    if opts.inspectOnly
        outDir = '';
        if isfield(opts, 'outDir') && ~isempty(opts.outDir)
            outDir = opts.outDir;
        elseif isfield(opts, 'step6OutDir') && ~isempty(opts.step6OutDir)
            outDir = opts.step6OutDir;
        end
    else
        outDir = uigetdir(fileparts(rawFile), 'Choose Step6 output folder');
        if isequal(outDir,0), outMat = ''; return; end
    end
end

opts.rawFile = rawFile;
opts.modelFile = modelFile;
opts.step6OutDir = outDir;
opts.outDir = outDir;

if ~opts.inspectOnly && ~isfolder(outDir)
    mkdir(outDir);
end

fprintf('\nRun_Model_On_One_Raw\n');
fprintf('Raw FIF:\n%s\n', rawFile);
fprintf('Model:\n%s\n', modelFile);
if opts.inspectOnly
    fprintf('Inspecting interval scores.\n');
else
    fprintf('Output folder:\n%s\n', outDir);
end
report_progress(opts, 0.02, 'Loading model and metadata...');

%% ------------------------- Load model/metadata ----------------------------
[M, predictor, detectedMode] = load_trained_model(modelFile);
requestedMode = lower(strtrim(char(string(opts.detectorMode))));
if ~isempty(requestedMode) && ~strcmp(requestedMode, 'auto') && ~strcmp(requestedMode, detectedMode)
    error('Selected %s detector, but the model file contains a %s predictor:\n%s', ...
        requestedMode, detectedMode, modelFile);
end
opts.detectorMode = detectedMode;
if strcmp(detectedMode, 'feature') && isfield(M, 'featureThreshold') && ...
        ~isfield(optsIn, 'probThreshold') && isfinite(double(M.featureThreshold))
    opts.probThreshold = double(M.featureThreshold);
end
fprintf('Probability threshold: %.3f\n', opts.probThreshold);
useNormalizationC = isfield(M, 'normalizationC') || ...
    (isfield(M, 'spikeScoutMeta') && isstruct(M.spikeScoutMeta) && ...
     isfield(M.spikeScoutMeta, 'requiredPredictor') && ...
     strcmp(M.spikeScoutMeta.requiredPredictor, 'SpikeScout_Predict_Run_C'));
if useNormalizationC
    [prep, FsModel, Cmodel, Tmodel, opts.winSec] = load_c_metadata(M, predictor, detectedMode);
    opts.datasetFile = '';
    opts.metadataSource = 'embedded Normalization C';
    opts.normalizationVersion = M.normalizationC.version;
    opts.trainingPreprocessSpec = M.spikeScoutMeta.preprocessSpec;
    trainingBandpass = prep.bpFreq;
    % An explicit enabled GUI filter controls the CNN input.
    if isfield(optsIn, 'bpFreq') && opts.useBandpass
        assert(isnumeric(opts.bpFreq) && isreal(opts.bpFreq) && ...
            numel(opts.bpFreq) == 2, 'NormalizationC:Bandpass', ...
            'Choose a 1-70 Hz or 5-50 Hz bandpass for Normalization C scoring.');
        requestedBandpass = double(opts.bpFreq(:).');
        assert(isequal(requestedBandpass, [1 70]) || ...
            isequal(requestedBandpass, [5 50]), 'NormalizationC:Bandpass', ...
            'Choose a 1-70 Hz or 5-50 Hz bandpass for Normalization C scoring.');
        prep.bpFreq = requestedBandpass;
    elseif isfield(optsIn, 'useBandpass') && ~opts.useBandpass
        fprintf('GUI bandpass is off. Using the model''s saved bandpass for CNN scoring.\n');
    end
    opts.bandpassOverride = ~isequal(prep.bpFreq, trainingBandpass);
    if opts.bandpassOverride && isequal(prep.bpFreq, [5 50])
        % The selected band excludes the 60 Hz line-noise region.
        prep.lineNoiseMethod = 'none';
        prep.lineFrequency = 0;
        prep.notchBandHz = [];
        prep.notchDesignOrder = [];
    end
    opts.useBandpass = true;
    opts.bpFreq = prep.bpFreq;
    opts.bpOrder = prep.bpOrder;
    fprintf('CNN input bandpass: %.1f-%.1f Hz (training: %.1f-%.1f Hz).\n', ...
        prep.bpFreq(1), prep.bpFreq(2), trainingBandpass(1), trainingBandpass(2));
    if isfield(M.spikeScoutMeta, 'sourceDatasetFile')
        opts.sourceDatasetFile = M.spikeScoutMeta.sourceDatasetFile;
    end
    mu = [];
    sig = [];
    fprintf('Using embedded Normalization C metadata. Line-noise method: %s\n', ...
        prep.lineNoiseMethod);
else
    [mu, sig, FsModel, Cmodel, Tmodel, metadataSource, datasetFile] = ...
        load_model_norm_and_size(M, predictor, opts, modelFile);
    opts.datasetFile = datasetFile;
    opts.metadataSource = metadataSource;

    mu = single(mu(:));
    sig = single(sig(:));
    sig(sig == 0 | isnan(sig)) = 1;
    mu(isnan(mu)) = 0;
end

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
fprintf('Detector mode: %s\n', detectedMode);

%% ------------------------- Load raw data ---------------------------------
report_progress(opts, 0.08, 'Loading and preprocessing raw MEG data...');
runC = [];
if useNormalizationC
    if isfield(opts, 'badChannels'), prep.badChannels = opts.badChannels; end
    if isfield(opts, 'excludedIntervalsSec'), prep.excludedIntervalsSec = opts.excludedIntervalsSec; end
    runC = SpikeScout_Prepare_Run_C(rawFile, prep);
    dataMat = runC.data;
    chanLabels = cellstr(runC.channelLabels(:));
    FsData = runC.Fs;
    hdrInfo = read_fif_header_info(rawFile);
    opts.normalizationRunStats = runC.normalization;
    opts.preprocessSpec = runC.options;
    opts.lineNoiseSpec = runC.lineNoiseSpec;
else
    [dataMat, chanLabels, FsData, hdrInfo] = load_continuous_meg(rawFile, FsModel, opts);


    [dataMat, chanLabels, channelAlignment] = ...
        align_raw_channels_to_model(dataMat, chanLabels, M, Cmodel);

    opts.channelAlignment = channelAlignment;
end

report_progress(opts, 0.20, 'Raw MEG data loaded.');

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
if opts.inspectOnly && ~opts.inspectOriginalScan
    % Compare scores on the same sample grid as the original candidate scan.
    gridAnchor = firstCenter;
    if isfield(opts, 'scanFirstCenterSampleLocal') && ...
            isscalar(opts.scanFirstCenterSampleLocal) && isfinite(opts.scanFirstCenterSampleLocal)
        gridAnchor = round(opts.scanFirstCenterSampleLocal);
    end
    startSample = tStartSec * FsModel;
    endSample = tEndSec * FsModel;
    firstCenter = max(firstCenter, ceil(startSample - 4*eps(startSample)) + 1);
    firstCenter = firstCenter + mod(gridAnchor - firstCenter, strideSamp);
    lastCenter = min(lastCenter, floor(endSample + 4*eps(endSample)) + 1);
else
    if isfinite(tStartSec)
        firstCenter = max(firstCenter, floor(tStartSec * FsModel) + 1);
    end
    if isfinite(tEndSec)
        lastCenter = min(lastCenter, floor(tEndSec * FsModel) + 1);
    end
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
if ~opts.inspectOnly && isfield(opts, 'refineToGfpPeak') && opts.refineToGfpPeak
    fprintf('Refine to local GFP peak: ON | window +/- %.3f sec | eventTimeSec corrected=%d\n', ...
        opts.refineWinSec, double(opts.useRefinedTimeForEvent));
end

%% ------------------------- Predict --------------------------------------
report_progress(opts, 0.22, sprintf('Scanning %d model windows...', numel(centers)));
if useNormalizationC
    pSpikeAll = predict_centers_c(predictor, runC, centers, opts);
elseif strcmp(detectedMode, 'feature')
    pSpikeAll = predict_feature_centers(predictor, M, dataMat, centers, ...
        nPre, nPost, Cmodel, Tmodel, mu, sig, opts);
else
    pSpikeAll = predict_centers(predictor, dataMat, centers, ...
        nPre, nPost, Cmodel, Tmodel, mu, sig, opts);
end

% Retain every scan window before thresholding, including NaN QC skips.
scanScores = struct('centerTimeSec', (double(centers) - 1) ./ FsModel, ...
    'probSpike', pSpikeAll, 'probThreshold', opts.probThreshold);
if opts.inspectOnly
    inspection = scanScores;
    report_progress(opts, 1.00, sprintf('Scored %d of %d windows', ...
        nnz(isfinite(pSpikeAll)), numel(centers)));
    return;
end

%% ------------------------- Candidate selection ---------------------------
keep = find(pSpikeAll >= opts.probThreshold);

fprintf('Raw threshold crossings: %d / %d\n', numel(keep), numel(centers));

if isempty(keep)
    selected = [];
else
    selected = nonmax_suppress_candidates(centers(keep), pSpikeAll(keep), round(opts.minSeparationSec * FsModel));
end

fprintf('Candidates after merge: %d\n', numel(selected));
report_progress(opts, 0.94, sprintf('Preparing %d candidate(s)...', numel(selected)));

Tfull = make_candidate_table(selected, centers, pSpikeAll, dataMat, mu, sig, FsModel, hdrInfo, opts, runC);
Tfull = add_step6_metadata_columns(Tfull, rawFile, modelFile, opts);

%% ------------------------- Save -----------------------------------------
rawBase = clean_raw_base(rawFile);
thrTag = sprintf('gt%d', round(opts.probThreshold * 100));
if opts.useBandpass
    bpTag = sprintf('_bp%d_%d', round(opts.bpFreq(1)), round(opts.bpFreq(2)));
else
    bpTag = '';
end
if useNormalizationC
    bpTag = [bpTag '_normC'];
    if opts.bandpassOverride
        bpTag = sprintf('%s_trained%d_%d', bpTag, ...
            round(trainingBandpass(1)), round(trainingBandpass(2)));
    end
end
intervalTag = '';
if isfinite(opts.tStartSec) || isfinite(opts.tEndSec)
    if isfinite(opts.tStartSec), t0 = opts.tStartSec; else, t0 = 0; end
    if isfinite(opts.tEndSec), t1 = opts.tEndSec; else, t1 = opts.scanActualEndSec; end
    intervalTag = sprintf('_t%s_%s', format_time_tag(t0), format_time_tag(t1));
end
if strcmp(detectedMode, 'feature')
    detectorTag = 'feature_classifier';
else
    detectorTag = 'model';
end
outBase = sprintf('%s_%s_candidates_%s%s%s_refined_full', rawBase, detectorTag, thrTag, bpTag, intervalTag);
outMat = fullfile(outDir, [outBase '.mat']);
outCsv = fullfile(outDir, [outBase '.csv']);

FsData = FsModel; 
FsModel = FsModel; 
rawFile = rawFile; 
modelFile = modelFile; 
chanLabels = chanLabels; 
hdrInfo = hdrInfo; 

report_progress(opts, 0.97, 'Saving candidate MAT and CSV...');
optsRuntime = opts;
if isfield(opts, 'progressCallback')
    opts = rmfield(opts, 'progressCallback');
end
save(outMat, 'Tfull', 'opts', 'scanScores', 'FsModel', 'FsData', 'rawFile', 'modelFile', 'chanLabels', 'hdrInfo', '-v7.3');
writetable(Tfull, outCsv);
report_progress(optsRuntime, 1.00, sprintf('Complete: %d candidate(s)', height(Tfull)));

fprintf('\nSaved Step6 candidate MAT:\n%s\n', outMat);
fprintf('Saved CSV:\n%s\n', outCsv);
end

function opts = default_opts(optsIn)
opts = struct();
opts.probThreshold = 0.75;
opts.inspectOnly = false;
opts.inspectOriginalScan = false;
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
opts.detectorMode = 'auto';
opts.progressCallback = [];

f = fieldnames(optsIn);
for ii = 1:numel(f)
    opts.(f{ii}) = optsIn.(f{ii});
end
end

function [M, predictor, detectorMode] = load_trained_model(modelFile)
if ~isfile(modelFile)
    error('Model file not found:\n%s', modelFile);
end
M = load(modelFile);
if isfield(M, 'featureModel')
    predictor = M.featureModel;
    detectorMode = 'feature';
elseif isfield(M, 'bestNet')
    predictor = M.bestNet;
    detectorMode = 'dl';
elseif isfield(M, 'net')
    predictor = M.net;
    detectorMode = 'dl';
elseif isfield(M, 'netFinal')
    predictor = M.netFinal;
    detectorMode = 'dl';
else
    error('Model file does not contain featureModel, bestNet, net, or netFinal.');
end
end

function [prep, Fs, C, T, windowSec] = load_c_metadata(M, net, detectedMode)
assert(strcmp(detectedMode, 'dl') && isa(net, 'dlnetwork') && ...
    contains(class(net.Layers(1)), 'SequenceInputLayer'), ...
    'NormalizationC:Network', 'Expected a Normalization C sequence dlnetwork.');
assert(isfield(M, 'bestEpoch') && isscalar(M.bestEpoch) && ...
    isfinite(M.bestEpoch) && M.bestEpoch >= 1, ...
    'NormalizationC:Checkpoint', 'Select a trained Normalization C checkpoint.');
assert(isfield(M, 'normalizationC') && isstruct(M.normalizationC) && ...
    isscalar(M.normalizationC) && isfield(M.normalizationC, 'version') && ...
    strcmp(M.normalizationC.version, 'run_type_robust_v1'), ...
    'NormalizationC:Metadata', 'Expected run_type_robust_v1 metadata.');
assert(isfield(M, 'spikeScoutMeta') && isstruct(M.spikeScoutMeta) && ...
    isscalar(M.spikeScoutMeta), 'NormalizationC:Metadata', 'Missing spikeScoutMeta.');
meta = M.spikeScoutMeta;
assert(all(isfield(meta, {'FsModel','Cmodel','Tmodel','windowSec', ...
    'chanLabels','preprocessSpec','classOrder'})), ...
    'NormalizationC:Metadata', 'Incomplete Normalization C metadata.');
Fs = meta.FsModel;
C = meta.Cmodel;
T = meta.Tmodel;
windowSec = meta.windowSec;
assert(isequal(Fs, 200) && isequal(C, 306) && isequal(T, 151) && ...
    isequal(windowSec, [-0.25 0.5]) && isequal(meta.classOrder, [0 1]), ...
    'NormalizationC:Metadata', 'Unexpected sample rate, dimensions, window or class order.');
assert(numel(meta.chanLabels) == C, ...
    'NormalizationC:Metadata', 'Missing the training channel order.');
prep = meta.preprocessSpec;
assert(isstruct(prep) && isscalar(prep) && ...
    all(isfield(prep, {'Fs','bpFreq','bpOrder','lineNoiseMethod'})) && prep.Fs == Fs, ...
    'NormalizationC:Metadata', 'Invalid saved preprocessing settings.');
prep.channelLabels = meta.chanLabels;
end

function [mu, sig, Fs, C, T, metadataSource, datasetFile] = load_model_norm_and_size(M, net, opts, modelFile)
datasetFile = '';
[ok, mu, sig, Fs, C, T, metadataSource] = try_model_embedded_metadata(M, net);
if ok
    fprintf('Using embedded SpikeScout model metadata: %s\n', metadataSource);
    return;
end

try
    datasetFile = determine_dataset_file(M, opts);
    [mu, sig, Fs, C, T] = load_dataset_norm_and_size(datasetFile);
    metadataSource = ['dataset: ' datasetFile];
catch ME
    error(['Could not load model preprocessing metadata.\n\n' ...
        'For deployment, create a self-contained model once with:\n' ...
        '  SpikeScout_Pack_Model_Metadata(modelFile, datasetFile)\n\n' ...
        'Original error:\n%s'], ME.message);
end
end

function [ok, mu, sig, Fs, C, T, metadataSource] = try_model_embedded_metadata(M, net)
ok = false;
mu = [];
sig = [];
Fs = [];
C = [];
T = [];
metadataSource = '';

if isfield(M, 'spikeScoutMeta') && isstruct(M.spikeScoutMeta)
    meta = M.spikeScoutMeta;
    if isfield(meta, 'mu') && isfield(meta, 'sig') && isfield(meta, 'FsModel') && isfield(meta, 'Cmodel') && isfield(meta, 'Tmodel')
        mu = meta.mu;
        sig = meta.sig;
        Fs = meta.FsModel;
        C = meta.Cmodel;
        T = meta.Tmodel;
        metadataSource = 'spikeScoutMeta';
        ok = true;
        return;
    end
end

if all(isfield(M, {'mu','sig','FsModel','Cmodel','Tmodel'}))
    mu = M.mu;
    sig = M.sig;
    Fs = M.FsModel;
    C = M.Cmodel;
    T = M.Tmodel;
    metadataSource = 'top-level model metadata';
    ok = true;
    return;
end

% Older models fall through to datasetFile lookup.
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

hdrInfo = read_fif_header_info(rawFile);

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

function [dataMat, chanLabels, info] = ...
    align_raw_channels_to_model(dataMat, chanLabels, M, Cmodel)

info = struct();
info.expectedCount = Cmodel;
info.loadedCount = size(dataMat,1);
info.metadataSource = '';
info.reordered = false;
info.permutation = [];

if size(dataMat,1) ~= numel(chanLabels)
    error(['MEG data/label mismatch: data has %d rows but there are ' ...
        '%d channel labels.'],size(dataMat,1),numel(chanLabels));
end

%% Obtain the channel order used during training
expected = strings(0,1);

if isfield(M,'spikeScoutMeta') && ...
        isstruct(M.spikeScoutMeta) && ...
        isfield(M.spikeScoutMeta,'chanLabels') && ...
        ~isempty(M.spikeScoutMeta.chanLabels)

    expected = string(M.spikeScoutMeta.chanLabels(:));
    info.metadataSource = 'spikeScoutMeta.chanLabels';

elseif isfield(M,'chanLabels') && ~isempty(M.chanLabels)

    expected = string(M.chanLabels(:));
    info.metadataSource = 'top-level chanLabels';
end

if isempty(expected)
    error(['The model bundle has no channel-order metadata. Add the ' ...
        'training channel labels to spikeScoutMeta.chanLabels before ' ...
        'running the model on raw data.']);
end

expected = upper(strtrim(expected));
actualOriginal = string(chanLabels(:));
actual = upper(strtrim(actualOriginal));

if numel(expected) ~= Cmodel
    error(['Model contains %d expected channel labels, but Cmodel=%d. ' ...
        'The bundle metadata is inconsistent.'], ...
        numel(expected),Cmodel);
end

if numel(unique(expected)) ~= numel(expected)
    error('The model channel list contains duplicate labels.');
end

if numel(unique(actual)) ~= numel(actual)
    error('The raw data contain duplicate MEG channel labels.');
end

%% Find each training channel in the current raw data
[found,location] = ismember(expected,actual);

if any(~found)
    missing = expected(~found);
    nShow = min(10,numel(missing));
    missingText = strjoin(cellstr(missing(1:nShow)),', ');

    if numel(missing) > nShow
        missingText = sprintf('%s, ...',missingText);
    end

    error('Raw file is missing %d model channel(s): %s', ...
        sum(~found),missingText);
end

if numel(unique(location)) ~= numel(location)
    error('Could not construct a unique channel-order permutation.');
end

%% Reorder and retain only the model channels
identityOrder = (1:Cmodel)';
info.reordered = ~isequal(location(:),identityOrder);
info.permutation = location(:);

dataMat = dataMat(location,:);
chanLabels = cellstr(actualOriginal(location));

fprintf(['Model channel alignment: %d channels | reordered=%d | ' ...
    'source=%s\n'], ...
    Cmodel,double(info.reordered),info.metadataSource);

if info.reordered
    fprintf('  Raw first channel:   %s\n',actualOriginal(1));
    fprintf('  Model first channel: %s\n',expected(1));
end
end

function hdrInfo = read_fif_header_info(rawFile)
hdr = ft_read_header(rawFile);
hdrInfo = struct();
hdrInfo.Fs = hdr.Fs;
try, hdrInfo.first_samp = double(hdr.orig.raw.first_samp); catch, hdrInfo.first_samp = 0; end
try, hdrInfo.sfreq = double(hdr.orig.sfreq); catch, hdrInfo.sfreq = hdr.Fs; end
end

function pSpikeAll = predict_centers_c(net, runC, centers, opts)
% Match the CPU inference path used by SpikeScout_Predict_Run_C.
net = dlupdate(@gather, net);
state = net.State;
for k = 1:height(state), state.Value{k} = gather(state.Value{k}); end
net.State = state;

N = numel(centers);
pSpikeAll = nan(N, 1);
for first = 1:opts.miniBatchSize:N
    last = min(first + opts.miniBatchSize - 1, N);
    rows = first:last;
    localSeconds = (double(centers(rows)) - 1) ./ runC.Fs;
    [X, audit] = SpikeScout_Epochs_C(runC, localSeconds, opts.winSec);
    if any(audit.Keep)
        dlX = make_dlX_for_model(net, X, false);
        scores = predict(net, dlX);
        assert(finddim(scores, 'C') == 1, 'NormalizationC:Output', ...
            'Expected the output class dimension first.');
        P = gather(extractdata(scores));
        assert(isequal(size(P), [2 nnz(audit.Keep)]) && ...
            all(isfinite(P(:))) && all(P(:) >= 0 & P(:) <= 1) && ...
            all(abs(sum(P, 1) - 1) < 1e-4), ...
            'NormalizationC:Output', 'Expected two softmax probabilities per kept window.');
        pSpikeAll(rows(audit.Keep)) = double(P(2, :)).';
    end
    if mod(last, opts.miniBatchSize * 20) == 0 || last == N
        report_progress(opts, 0.22 + 0.68 * last / N, ...
            sprintf('Normalization C prediction: %d / %d windows', last, N));
    end
end
fprintf('Normalization C: scored %d/%d windows; skipped %d at edges or QC intervals.\n', ...
    nnz(isfinite(pSpikeAll)), N, nnz(~isfinite(pSpikeAll)));
assert(opts.inspectOnly || any(isfinite(pSpikeAll)), 'NormalizationC:NoWindows', ...
    'No scan windows survived the Normalization C quality mask.');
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
        report_progress(opts, 0.22 + 0.68 .* double(e) ./ max(1,double(N)), ...
            sprintf('Model prediction: %d / %d windows', e, N));
    end
end
end

function pSpikeAll = predict_feature_centers(featureModel, M, dataMat, centers, nPre, nPost, Cmodel, Tmodel, mu, sig, opts)
if exist('SpikeScout_Compute_Epoch_Features', 'file') ~= 2
    error(['SpikeScout_Compute_Epoch_Features.m was not found on the MATLAB path. ' ...
        'It must be distributed with the feature-classifier runner.']);
end

[featureNames, featureMean, featureStd] = feature_normalization_from_model(M);
N = numel(centers);
pSpikeAll = nan(N,1);
fprintf('Feature classifier: CPU inference with %d standardized features.\n', numel(featureNames));

for s = 1:opts.miniBatchSize:N
    e = min(s + opts.miniBatchSize - 1, N);
    idx = s:e;
    X = zeros(numel(idx), Cmodel, Tmodel, 'single');

    for jj = 1:numel(idx)
        centerSample = centers(idx(jj));
        win = (centerSample-nPre):(centerSample+nPost);
        Xi = dataMat(1:Cmodel, win);
        Xi = bsxfun(@rdivide, bsxfun(@minus, Xi, mu(1:Cmodel)), sig(1:Cmodel));
        X(jj,:,:) = reshape(single(Xi), [1 Cmodel Tmodel]);
    end

    F = SpikeScout_Compute_Epoch_Features(X);
    missing = setdiff(featureNames, F.Properties.VariableNames);
    if ~isempty(missing)
        error('Feature extractor is missing trained feature(s): %s', strjoin(missing, ', '));
    end
    A = table2array(F(:, featureNames));
    A = bsxfun(@rdivide, bsxfun(@minus, double(A), featureMean), featureStd);
    A(~isfinite(A)) = 0;
    pSpikeAll(idx) = predict_logistic_score(featureModel, A);

    if mod(e, opts.miniBatchSize * 20) == 0 || e == N
        fprintf('  feature-predicted %d / %d\n', e, N);
        report_progress(opts, 0.22 + 0.68 .* double(e) ./ max(1,double(N)), ...
            sprintf('Feature prediction: %d / %d windows', e, N));
    end
end
end

function [featureNames, featureMean, featureStd] = feature_normalization_from_model(M)
if ~isfield(M, 'featureInfo') || ~istable(M.featureInfo)
    error(['Feature model is missing featureInfo. Rerun Step15 to save the ' ...
        'training feature means and standard deviations.']);
end

required = {'Feature','TrainMean','TrainStd'};
if ~all(ismember(required, M.featureInfo.Properties.VariableNames))
    error('featureInfo must contain Feature, TrainMean, and TrainStd columns.');
end

featureNames = cellstr(string(M.featureInfo.Feature(:)))';
featureMean = double(M.featureInfo.TrainMean(:))';
featureStd = double(M.featureInfo.TrainStd(:))';
if isempty(featureNames) || numel(featureNames) ~= numel(featureMean) || ...
        numel(featureNames) ~= numel(featureStd)
    error('featureInfo has inconsistent feature-name/normalization lengths.');
end
featureStd(~isfinite(featureStd) | featureStd < eps) = 1;
featureMean(~isfinite(featureMean)) = 0;
end

function p = predict_logistic_score(model, X)
[~, score] = predict(model, X);
if size(score,2) >= 2
    positiveColumn = 2;
    try
        classNames = string(model.ClassNames);
        hit = find(classNames == "1", 1, 'first');
        if ~isempty(hit), positiveColumn = hit; end
    catch
    end
    p = score(:,positiveColumn);
else
    p = 1 ./ (1 + exp(-score(:)));
end
if any(p < 0 | p > 1 | ~isfinite(p))
    p = 1 ./ (1 + exp(-p));
end
p = min(max(double(p(:)), 0), 1);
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

function Tfull = make_candidate_table(selectedIdxInKeep, centers, pSpikeAll, dataMat, mu, sig, Fs, hdrInfo, opts, runC)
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
    if isempty(runC)
        Cuse = min([size(dataMat,1), numel(mu), numel(sig)]);
        muUse = single(mu(1:Cuse));
        sigUse = single(sig(1:Cuse));
        sigUse(sigUse == 0 | isnan(sigUse)) = 1;
    end
    for iiRef = 1:numel(selCenters)
        c0 = double(selCenters(iiRef));
        lo = max(1, round(c0 - refineWinSamp));
        hi = min(size(dataMat,2), round(c0 + refineWinSamp));
        if isempty(runC)
            if hi <= lo, continue; end
            seg = single(dataMat(1:Cuse, lo:hi));
            seg = bsxfun(@rdivide, bsxfun(@minus, seg, muUse), sigUse);
        else
            % Refine within the same centered, scaled epoch used for scoring.
            modelStart = c0 - round(abs(opts.winSec(1)) * Fs);
            modelEnd = modelStart + opts.Tmodel - 1;
            lo = max(lo, modelStart);
            hi = min(hi, modelEnd);
            if hi <= lo, continue; end
            modelEpoch = SpikeScout_NormalizationC('apply', ...
                dataMat(:, modelStart:modelEnd), runC.normalization);
            seg = modelEpoch(:, (lo:hi) - modelStart + 1);
        end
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
if isfield(opts, 'detectorMode') && ~isempty(opts.detectorMode)
    Tfull.sourceDetector = repmat({char(string(opts.detectorMode))}, N, 1);
end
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

function report_progress(opts, fraction, messageText)
if nargin < 3 || isempty(messageText), messageText = 'Working...'; end
if nargin < 2 || ~isfinite(fraction), fraction = 0; end
if ~isstruct(opts) || ~isfield(opts, 'progressCallback') || ...
        ~isa(opts.progressCallback, 'function_handle')
    return;
end
try
    opts.progressCallback(max(0,min(1,double(fraction))), char(string(messageText)));
catch
    % Progress feedback must never interrupt detector processing.
end
end
