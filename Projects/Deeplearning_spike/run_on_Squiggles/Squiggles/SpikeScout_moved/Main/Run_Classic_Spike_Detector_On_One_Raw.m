function outMat = Run_Classic_Spike_Detector_On_One_Raw(rawFile, modelFile, outDir, optsIn)
%% ------------------------------------------------------------------------
% Step6_Run_Classic_Spike_Detector_On_One_Raw.m
%
% Run the classic threshold-based MEG spike detector on one raw FIF file and
% save a Step6-style candidate MAT that Step7a can review.
%
% This wraps the MR3 detector logic:
%   sqrt(abs(5-50 Hz filtered normalized MEG))
%   global/local z threshold across channels
%   peak search around threshold crossing
%
% The modelFile input is ignored; it is kept only so Step7c can call this
% with the same signature as the DL runner.
% -------------------------------------------------------------------------

if nargin < 1 || isempty(rawFile)
    [f,p] = uigetfile({'*.fif;*.fif.gz','FIF files (*.fif, *.fif.gz)'; '*.*','All files'}, 'Choose raw FIF file');
    if isequal(f,0), outMat = ''; return; end
    rawFile = fullfile(p,f);
end
if nargin < 3 || isempty(outDir)
    outDir = uigetdir(fileparts(rawFile), 'Choose classic Step6 output folder');
    if isequal(outDir,0), outMat = ''; return; end
end
if nargin < 4 || isempty(optsIn)
    optsIn = struct();
end

opts = default_opts(optsIn);
opts.rawFile = rawFile;
opts.modelFile = modelFile;
opts.outDir = outDir;
opts.step6OutDir = outDir;
opts.sourceDetector = 'classic-MR3';

if exist(opts.ftRoot, 'dir')
    addpath(opts.ftRoot);
    ft_defaults;
elseif exist('ft_preprocessing','file') ~= 2
    error('FieldTrip not found. Set opts.ftRoot or add FieldTrip to path.');
end

if ~exist(outDir, 'dir')
    mkdir(outDir);
end
if ~isfile(rawFile)
    error('Raw FIF file not found:\n%s', rawFile);
end

fprintf('\nStep6 classic MR3 spike detector\n');
fprintf('Raw FIF:\n%s\n', rawFile);
fprintf('Output folder:\n%s\n', outDir);
fprintf('Classic settings: z=%.2f | band %.1f-%.1f Hz | min interval %.3f s | stats=%s\n', ...
    opts.classicZThresh, opts.classicSpikeBand(1), opts.classicSpikeBand(2), ...
    opts.classicMinIntervalSec, opts.classicStatsWinType);

%% ------------------------- Load raw data --------------------------------
cfg = [];
cfg.dataset = rawFile;
cfg.continuous = 'yes';
cfg.channel = {'meg'};
if isfield(opts, 'classicPrecision') && strcmpi(opts.classicPrecision, 'single')
    cfg.precision = 'single';
end
raw = ft_preprocessing(cfg);

rawData = raw.trial{1};
chanLabelsAll = raw.label(:);
FsData = raw.fsample;

isMEG = startsWith(string(chanLabelsAll), 'MEG');
if ~any(isMEG)
    error('No MEG channels found in raw file.');
end

dataMEG = single(rawData(isMEG,:)) .* single(opts.megScaleFactor);
chanLabels = cellstr(string(chanLabelsAll(isMEG)));

% Normalize magnetometers and gradiometers separately as in the original batch script.
isMag = endsWith(string(chanLabels), '1');
isGrad = endsWith(string(chanLabels), '2') | endsWith(string(chanLabels), '3');
dataNorm = zeros(size(dataMEG), 'single');
if any(isMag)
    medMag = median(abs(dataMEG(isMag,:)), 2, 'omitnan');
    medMag(medMag == 0 | isnan(medMag)) = 1;
    dataNorm(isMag,:) = bsxfun(@rdivide, dataMEG(isMag,:), medMag);
end
if any(isGrad)
    medGrad = median(abs(dataMEG(isGrad,:)), 2, 'omitnan');
    medGrad(medGrad == 0 | isnan(medGrad)) = 1;
    dataNorm(isGrad,:) = bsxfun(@rdivide, dataMEG(isGrad,:), medGrad);
end
clear raw rawData dataMEG

fprintf('Loaded %d MEG channels | Fs %.3f Hz | duration %.1f sec\n', ...
    size(dataNorm,1), FsData, size(dataNorm,2)/FsData);

%% ------------------------- Run detector ---------------------------------
cfgdet = struct();
cfgdet.dtype = 'meg';
cfgdet.fs = FsData;
cfgdet.spikeband = opts.classicSpikeBand;
cfgdet.statswin = opts.classicStatsWinSec;
cfgdet.zthresh = opts.classicZThresh;
cfgdet.minterval = opts.classicMinIntervalSec;
cfgdet.revspikes = 0;
cfgdet.statswinType = opts.classicStatsWinType;
cfgdet.useReviewBandAmplitude = opts.classicUseReviewBandAmplitude;

[chspikes, allspikes, eventInfo] = classic_detect_meg_spikes_mr3(dataNorm, chanLabels, cfgdet);
allspikes = unique(round(allspikes(:)));
allspikes = enforce_min_separation(allspikes, FsData, opts.classicMinIntervalSec);

fprintf('Classic candidates after min separation: %d\n', numel(allspikes));

%% ------------------------- Save Step6-compatible output ------------------
hdr = ft_read_header(rawFile);
hdrInfo = struct();
hdrInfo.Fs = FsData;
try, hdrInfo.first_samp = double(hdr.orig.raw.first_samp); catch, hdrInfo.first_samp = 0; end
try, hdrInfo.sfreq = double(hdr.orig.sfreq); catch, hdrInfo.sfreq = FsData; end

Tfull = make_classic_candidate_table(allspikes, eventInfo, FsData, hdrInfo, rawFile, modelFile, opts);
eventSampleLocal = double(allspikes(:)); 
FsModel = FsData; 
rawFile = rawFile; 
modelFile = modelFile; 
chanLabels = chanLabels(:); 
chspikes = chspikes; 
allspikes = allspikes; 
opts6 = opts; 

rawBase = clean_raw_base(rawFile);
zTag = sprintf('z%d', round(opts.classicZThresh * 10));
bpTag = sprintf('bp%d_%d', round(opts.classicSpikeBand(1)), round(opts.classicSpikeBand(2)));
outBase = sprintf('%s_classic_%s_%s_candidates_refined_full', rawBase, zTag, bpTag);
outMat = fullfile(outDir, [outBase '.mat']);
outCsv = fullfile(outDir, [outBase '.csv']);
outEve = fullfile(outDir, [outBase '.eve']);

save(outMat, 'Tfull', 'opts', 'opts6', 'FsModel', 'FsData', 'rawFile', 'modelFile', ...
    'chanLabels', 'hdrInfo', 'eventSampleLocal', 'chspikes', 'allspikes', '-v7.3');
writetable(Tfull, outCsv);
write_classic_eve(outEve, Tfull, hdrInfo);

fprintf('\nSaved classic Step6 candidate MAT:\n%s\n', outMat);
fprintf('Saved CSV:\n%s\n', outCsv);
fprintf('Saved EVE:\n%s\n', outEve);
end

%% ======================== Helpers =======================================

function opts = default_opts(optsIn)
opts = struct();
opts.ftRoot = '/data/MEG/meg_tools/fieldtrip/fieldtrip_2022';
opts.classicSpikeBand = [5 50];
opts.classicStatsWinSec = 2;
opts.classicZThresh = 5;
opts.classicMinIntervalSec = 0.2;
opts.classicStatsWinType = 'global';
opts.classicPrecision = 'single';
opts.classicUseReviewBandAmplitude = false;
opts.megScaleFactor = 1e15;
opts.probThreshold = nan;
opts.useBandpass = true;
opts.bpFreq = [5 50];

% Let Step7c controls feed the classic detector where sensible.
if isfield(optsIn, 'bpFreq') && ~isempty(optsIn.bpFreq)
    opts.classicSpikeBand = optsIn.bpFreq;
end
if isfield(optsIn, 'minSeparationSec') && ~isempty(optsIn.minSeparationSec)
    opts.classicMinIntervalSec = optsIn.minSeparationSec;
end
if isfield(optsIn, 'classicZThresh') && ~isempty(optsIn.classicZThresh)
    opts.classicZThresh = optsIn.classicZThresh;
elseif isfield(optsIn, 'probThreshold') && isfinite(optsIn.probThreshold)
    % In Step7c, the threshold box is reused as z-threshold for this runner.
    opts.classicZThresh = optsIn.probThreshold;
end

f = fieldnames(optsIn);
for ii = 1:numel(f)
    opts.(f{ii}) = optsIn.(f{ii});
end
end

function [chspikes, allspikes, eventInfo] = classic_detect_meg_spikes_mr3(mydat, chlabels, cfg)
[M,N] = size(mydat);
dtype = cfg.dtype;
fs = cfg.fs;
sdur = N/fs;
zthresh = cfg.zthresh;
minterval = cfg.minterval;
spikewin = max(minterval - 0.05, 0.05);
revspikes = cfg.revspikes;
spikeband = cfg.spikeband;
swin = fs * cfg.statswin;
eveWin = floor(spikewin * fs);
skipsamples = max(1, floor(minterval * fs));

fo = max(10, floor(5 * fs / spikeband(1)));
useReviewBandAmplitude = isfield(cfg, 'useReviewBandAmplitude') && logical(cfg.useReviewBandAmplitude);
if ~isa(mydat, 'single')
    mydat = single(mydat);
end
fprintf('Filtering %s data for classic detector...\n', dtype);
spikebanddat = ft_preproc_bandpassfilter(mydat, fs, spikeband, fo, 'fir');
spikebanddat = single(spikebanddat);
absrootbanddat = single(sqrt(abs(spikebanddat)));
revbanddat = [];
if useReviewBandAmplitude
    revband = [2 50];
    revbanddat = ft_preproc_bandpassfilter(mydat, fs, revband, fo, 'fir');
    revbanddat = single(revbanddat);
end
clear mydat

scount = zeros([1 M]);
allscount = 0;
sampsum = zeros([1 M]);
stimes = [];
allstimes = [];
allch = [];
allz = [];
allamp = [];
skends = floor(swin/2);

gmean = mean(absrootbanddat(:));
gsd = std(absrootbanddat(:), 0);
if gsd == 0 || isnan(gsd), gsd = 1; end

fprintf('Detecting transients in %s data...\n', dtype);
jj = skends + 1;
while ((skends < jj) && (jj < N-skends))
    if strcmp(cfg.statswinType, 'global')
        themean = gmean;
        thesd = gsd;
    elseif strcmp(cfg.statswinType, 'local')
        seg = absrootbanddat(:, jj-skends:jj+skends);
        themean = mean(seg(:));
        thesd = std(seg(:), 0);
        if thesd == 0 || isnan(thesd), thesd = gsd; end
    else
        error('Unknown statswinType: %s', cfg.statswinType);
    end

    [lmax,~] = max(absrootbanddat(:,jj));
    zNow = (lmax - themean) / thesd;
    if zNow > zthresh
        winstart = max(1, jj - eveWin);
        winend = min(N, jj + eveWin);
        dat = absrootbanddat(:, winstart:winend);
        [m,irows] = max(dat, [], 1);
        [~,wint] = max(m);
        ch = irows(wint);
        spiket = winstart + wint - 1;
        if useReviewBandAmplitude && ~isempty(revbanddat)
            samp = peak2peak_local(revbanddat(ch, winstart:winend));
        else
            samp = peak2peak_local(spikebanddat(ch, winstart:winend));
        end
        eventZ = (absrootbanddat(ch, spiket) - themean) / thesd;

        if revspikes
            % Non-interactive wrapper sets revspikes=0; block kept for parity.
            acceptEvent = true;
        else
            acceptEvent = true;
        end

        if acceptEvent
            scount(ch) = scount(ch) + 1;
            stimes(ch, scount(ch)) = spiket; %#ok<AGROW>
            allscount = allscount + 1;
            allstimes(allscount) = spiket; %#ok<AGROW>
            allch(allscount) = ch; %#ok<AGROW>
            allz(allscount) = eventZ; %#ok<AGROW>
            allamp(allscount) = samp; %#ok<AGROW>
            sampsum(ch) = sampsum(ch) + samp;
            jj = jj + skipsamples;
        else
            jj = jj + 1;
        end
    else
        jj = jj + 1;
    end
end

chspikes = struct();
chspikes.stimes = stimes;
chspikes.srates = (scount ./ sdur) * 3600;
chspikes.amps = sampsum ./ scount;
chspikes.amps(isnan(chspikes.amps)) = 0;
allspikes = sort(allstimes(:));

[~, ord] = sort(allstimes(:));
sampleLocal = double(allstimes(ord(:))); sampleLocal = sampleLocal(:);
peakChannelIndex = double(allch(ord(:))); peakChannelIndex = peakChannelIndex(:);
classicZ = double(allz(ord(:))); classicZ = classicZ(:);
classicAmplitude = double(allamp(ord(:))); classicAmplitude = classicAmplitude(:);
peakChannel = strings(numel(sampleLocal), 1);
if ~isempty(sampleLocal)
    peakChannel = string(chlabels(peakChannelIndex));
    peakChannel = peakChannel(:);
end
nEventInfo = numel(sampleLocal);
if numel(peakChannelIndex) ~= nEventInfo || numel(classicZ) ~= nEventInfo || ...
        numel(classicAmplitude) ~= nEventInfo || numel(peakChannel) ~= nEventInfo
    error('Classic eventInfo table size mismatch: sample=%d ch=%d z=%d amp=%d peak=%d', ...
        nEventInfo, numel(peakChannelIndex), numel(classicZ), numel(classicAmplitude), numel(peakChannel));
end
eventInfo = table(sampleLocal, peakChannelIndex, classicZ, classicAmplitude, peakChannel, ...
    'VariableNames', {'sampleLocal','peakChannelIndex','classicZ','classicAmplitude','peakChannel'});

fprintf('Classic detector raw events: %d\n', numel(allspikes));
end

function selected = enforce_min_separation(samples, Fs, minSepSec)
if isempty(samples)
    selected = samples;
    return;
end
samples = sort(samples(:));
minSepSamp = max(1, round(minSepSec * Fs));
selected = samples(1);
for ii = 2:numel(samples)
    if samples(ii) - selected(end) >= minSepSamp
        selected(end+1,1) = samples(ii); %#ok<AGROW>
    end
end
end

function Tfull = make_classic_candidate_table(samplesLocal, eventInfo, FsData, hdrInfo, rawFile, modelFile, opts)
N = numel(samplesLocal);
first_samp = hdrInfo.first_samp;
fs_hdr = hdrInfo.sfreq;
eventSampleAbs = round((double(samplesLocal)-1) ./ FsData .* fs_hdr) + first_samp;
eventTimeSec = (double(samplesLocal)-1) ./ FsData;

idx = (1:N)';
refinedSampleLocal = double(samplesLocal(:));
modelCenterSampleLocal = double(samplesLocal(:));
eventSampleLocal = double(samplesLocal(:));
eventSample = double(eventSampleAbs(:));
sample = double(eventSampleAbs(:));
eventTimeSec = eventTimeSec(:);
modelCenterTimeSec = eventTimeSec(:);
probSpike = ones(N,1);
predictedLabel = ones(N,1);
reviewLabel = nan(N,1);
reviewType = repmat({''}, N, 1);
reviewNotes = repmat({''}, N, 1);
rawFileCol = repmat({rawFile}, N, 1);
modelFileCol = repmat({modelFile}, N, 1);
sourceDetector = repmat({'classic-MR3'}, N, 1);
classicZThresh = repmat(opts.classicZThresh, N, 1);
classicMinIntervalSec = repmat(opts.classicMinIntervalSec, N, 1);
classicSpikeBandLow = repmat(opts.classicSpikeBand(1), N, 1);
classicSpikeBandHigh = repmat(opts.classicSpikeBand(2), N, 1);
classicZ = nan(N,1);
classicAmplitude = nan(N,1);
classicPeakChannel = repmat({''}, N, 1);

vars = {idx, refinedSampleLocal, modelCenterSampleLocal, eventSampleLocal, ...
    eventSample, sample, eventTimeSec, modelCenterTimeSec, probSpike, predictedLabel, ...
    reviewLabel, reviewType, reviewNotes, rawFileCol, modelFileCol, sourceDetector, ...
    classicZThresh, classicMinIntervalSec, classicSpikeBandLow, classicSpikeBandHigh, ...
    classicZ, classicAmplitude, classicPeakChannel};
varNames = {'idx','refinedSampleLocal','modelCenterSampleLocal','eventSampleLocal', ...
    'eventSample','sample','eventTimeSec','modelCenterTimeSec','probSpike','predictedLabel', ...
    'reviewLabel','reviewType','reviewNotes','rawFile','modelFile','sourceDetector', ...
    'classicZThresh','classicMinIntervalSec','classicSpikeBandLow','classicSpikeBandHigh', ...
    'classicZ','classicAmplitude','classicPeakChannel'};
for vv = 1:numel(vars)
    if size(vars{vv},1) ~= N
        error('Classic Tfull table size mismatch for %s: got %d rows, expected %d.', varNames{vv}, size(vars{vv},1), N);
    end
end
Tfull = table(vars{:}, 'VariableNames', varNames);

if ~isempty(eventInfo) && height(eventInfo) > 0
    for ii = 1:N
        [hitDist, hit] = min(abs(double(eventInfo.sampleLocal(:)) - double(samplesLocal(ii))));
        if ~isempty(hit) && hitDist <= max(1, round(0.010 * FsData))
            if ismember('classicZ', eventInfo.Properties.VariableNames)
                Tfull.classicZ(ii) = eventInfo.classicZ(hit);
                Tfull.probSpike(ii) = min(1, max(0, eventInfo.classicZ(hit) ./ max(opts.classicZThresh * 2, eps)));
            end
            if ismember('classicAmplitude', eventInfo.Properties.VariableNames)
                Tfull.classicAmplitude(ii) = eventInfo.classicAmplitude(hit);
            end
            if ismember('peakChannel', eventInfo.Properties.VariableNames)
                Tfull.classicPeakChannel{ii} = char(eventInfo.peakChannel(hit));
            end
        end
    end
end
end

function write_classic_eve(outEve, Tfull, hdrInfo)
fid = fopen(outEve, 'w');
if fid < 0
    warning('Could not open EVE file for writing: %s', outEve);
    return;
end
cleanupObj = onCleanup(@() fclose(fid));
first_samp = hdrInfo.first_samp;
fs_hdr = hdrInfo.sfreq;
fprintf(fid, '%d\t%f\t%d\t%d\t%s\n', first_samp, first_samp/fs_hdr, 0, 0, 'classic');
for ii = 1:height(Tfull)
    fprintf(fid, '%d\t%f\t%d\t%d\n', round(Tfull.eventSample(ii)), Tfull.eventTimeSec(ii) + first_samp/fs_hdr, 0, 5555);
end
end

function val = peak2peak_local(x)
if isempty(x)
    val = nan;
else
    val = max(x(:)) - min(x(:));
end
end

function rawBase = clean_raw_base(rawFile)
[~, rawBase, ext] = fileparts(rawFile);
if strcmpi(ext, '.gz')
    [~, rawBase] = fileparts(rawBase);
end
rawBase = regexprep(rawBase, '\.fif$', '');
end
