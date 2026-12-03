function Batch_Compute_Automatic_Feedback(filePattern, step6OutDir, optsIn)
%% ------------------------------------------------------------------------
% Step7b_Batch_Compute_Automatic_Feedback.m
%
% Non-interactive Step 7 batch scoring for Step 6 model candidates.
% Computes the same objective review-support scores used by Step7a5, assigns
% automatic feedback labels, and saves updated tables without opening a GUI.
%
% Usage:
%   Step7b_Batch_Compute_Automatic_Feedback('*_model_candidates_gt75_refined_full.mat', step6OutDir)
%   Step7b_Batch_Compute_Automatic_Feedback('one_file_model_candidates_gt75_refined_full.mat', step6OutDir)
%
% Outputs per Step 6 file:
%   *_autofeedback.mat
%   *_autofeedback.csv
%   *_autofeedback.xlsx
% -------------------------------------------------------------------------

clc;

if nargin < 1 || isempty(filePattern)
    filePattern = '*_model_candidates_gt75_refined_full.mat';
end

if nargin < 2 || isempty(step6OutDir)
    step6OutDir = pwd;
end

if nargin < 3 || isempty(optsIn)
    optsIn = struct();
end

opts = struct();
opts.ftRoot  = '/data/MEG/meg_tools/fieldtrip/fieldtrip_2022';
opts.mneRoot = '/MEG_data/MEG_Tools/mne';
opts.step6OutDir = step6OutDir;
opts.filePattern = filePattern;

opts.reviewWinSec = [-0.750 0.750];
opts.peakSearchSec = [-0.150 0.150];
opts.matchStep6Bandpass = true;
opts.reviewLoadChannels = 'all';
opts.computeReviewSupportScores = true;
opts.spatialClusterActivePrctile = 90;
opts.spatialClusterNeighborRadius = 0.25;
opts.useExistingInteractiveReview = true;
opts.overwriteExistingAutoFeedback = true;
opts.writeAutofeedbackTables = true;
opts.writeAutofeedbackSummary = true;

opts.useSpikeWaveTemplate = true;
opts.spikeTemplateFile = '/data/MEG/Research/SpikeDetection/DL_model/spike_wave_template_reviewed.mat';
opts.spikeTemplateAutoSpikeMinCorr = 0.55;
opts.spikeTemplateWeakCorr = 0.35;


opts.classicMetricEventWinSec = [-0.08 0.08];
opts.classicMetricBaselineGapSec = [-0.20 0.20];
opts.classicTransientZLow = 3;
opts.classicTransientZHigh = 8;
opts.classicP2PZLow = 4;
opts.classicP2PZHigh = 12;
opts.classicSupportZMin = 3;
opts.classicSupportGoodN = 12;
opts.classicSupportBroadFrac = 0.35;
opts.layoutFile = fullfile(opts.ftRoot, 'template', 'layout', 'neuromag306all.lay');
if ~isfile(opts.layoutFile)
    opts.layoutFile = 'neuromag306all.lay';
end

f = fieldnames(optsIn);
for ii = 1:numel(f)
    opts.(f{ii}) = optsIn.(f{ii});
end

if ~isdeployed
    if exist(opts.ftRoot, 'dir')
        addpath(opts.ftRoot);
        ft_defaults;
    else
        warning('FieldTrip root not found: %s. Continuing with existing MATLAB path.', opts.ftRoot);
    end

    if exist(opts.mneRoot, 'dir')
        addpath(genpath(opts.mneRoot));
    end

    rehash toolboxcache;
else
    % MATLAB Compiler fixes the packaged path. Avoid addpath, genpath, rehash,
    % and ft_defaults here because they may try to modify matlabpath.
end

opts.spikeTemplate = [];
opts.tSpikeTemplate = [];
if isfield(opts, 'useSpikeWaveTemplate') && opts.useSpikeWaveTemplate && ...
        isfield(opts, 'spikeTemplateFile') && exist(opts.spikeTemplateFile, 'file') == 2
    TT = load(opts.spikeTemplateFile, 'spikeWaveTemplate', 'tTemplate');
    opts.spikeTemplate = TT.spikeWaveTemplate;
    opts.tSpikeTemplate = TT.tTemplate;
    fprintf('Loaded spike waveform template:\n%s\n', opts.spikeTemplateFile);
elseif isfield(opts, 'useSpikeWaveTemplate') && opts.useSpikeWaveTemplate
    warning('Spike waveform template not found. Template scoring skipped: %s', opts.spikeTemplateFile);
end

L = dir(fullfile(opts.step6OutDir, opts.filePattern));
if isempty(L)
    error('No Step 6 full MAT files found:\n%s', fullfile(opts.step6OutDir, opts.filePattern));
end

step6Files = fullfile({L.folder}, {L.name})';
fprintf('\nFound %d Step 6 files for non-interactive feedback scoring.\n', numel(step6Files));

summaryRows = cell(numel(step6Files), 10);

for ff = 1:numel(step6Files)
    fprintf('\n============================================================\n');
    fprintf('Batch feedback file %d/%d:\n%s\n', ff, numel(step6Files), step6Files{ff});
    fprintf('============================================================\n');

    summaryRows(ff,:) = batch_score_one_step6_file(step6Files{ff}, opts);
end

summaryTable = cell2table(summaryRows, 'VariableNames', ...
    {'file','nEvents','nAutoSpike','nHardFP','nAutoNoSpike','nReview','nHumanSpike','nHumanNoSpike','nWeakTemplateHighProb','outMat'});

if opts.writeAutofeedbackSummary
    summaryCsv = fullfile(opts.step6OutDir, 'Step7b_autofeedback_summary.csv');
    writetable(summaryTable, summaryCsv);
    fprintf('\nSaved batch feedback summary:\n%s\n', summaryCsv);
end
fprintf('Done. No GUI was opened.\n');
end

function summaryRow = batch_score_one_step6_file(step6MatFile, opts)

[step6Dir, step6Base, ~] = fileparts(step6MatFile);
outMat  = fullfile(step6Dir, [step6Base '_autofeedback.mat']);
outCsv  = fullfile(step6Dir, [step6Base '_autofeedback.csv']);
outXlsx = fullfile(step6Dir, [step6Base '_autofeedback.xlsx']);

if isfile(outMat) && ~opts.overwriteExistingAutoFeedback
    fprintf('Autofeedback already exists, skipping:\n%s\n', outMat);
    R = load(outMat, 'Tfeedback');
    Tfeedback = R.Tfeedback;
    summaryRow = make_feedback_summary_row(step6MatFile, Tfeedback, outMat);
    return;
end

S = load(step6MatFile);

if ~isfield(S, 'Tfull')
    error('Step 6 MAT file does not contain Tfull: %s', step6MatFile);
end

if ~isfield(S, 'opts')
    error('Step 6 MAT file does not contain opts: %s', step6MatFile);
end

Tfull = S.Tfull;
opts6 = S.opts;

if height(Tfull) == 0
    warning('No events in Tfull: %s', step6MatFile);
    Tfeedback = Tfull;
    eventSampleLocal = [];
    rawFile = '';
    FsReview = NaN;
    chanLabels = {};
    TfullFeedback = Tfeedback;
save(outMat, 'Tfeedback','TfullFeedback','eventSampleLocal','opts','opts6','rawFile','FsReview','chanLabels','-v7.3');
    if opts.writeAutofeedbackTables
        writetable(Tfeedback, outCsv);
        writetable(Tfeedback, outXlsx);
    end
    summaryRow = make_feedback_summary_row(step6MatFile, Tfeedback, outMat);
    return;
end

rawFile = resolve_raw_file(S, Tfull, opts6);
if ~isfile(rawFile)
    error('Raw FIF file not found:\n%s', rawFile);
end

if opts.useExistingInteractiveReview
    reviewedMat = fullfile(step6Dir, [step6Base '_interactive_reviewed.mat']);
    if isfile(reviewedMat)
        R = load(reviewedMat, 'Treviewed');
        if isfield(R, 'Treviewed') && height(R.Treviewed) == height(Tfull)
            fprintf('Using existing human review labels from:\n%s\n', reviewedMat);
            Tfull = R.Treviewed;
        end
    end
end

Tfull = ensure_review_columns(Tfull);

fprintf('Loading raw MEG for scoring:\n%s\n', rawFile);
[dataMat, chanLabels, Fs] = load_meg_for_review(rawFile, opts, opts6);

chInfo = get_channel_groups(chanLabels);
if numel(chInfo.megIdx) < 306
    warning('Fewer than 306 MEG channels found: %d', numel(chInfo.megIdx));
end

nMegUse = min(306, numel(chInfo.megIdx));
megModelIdx = chInfo.megIdx(1:nMegUse);

if isfield(S, 'FsModel')
    FsReview = S.FsModel;
else
    FsReview = Fs;
end

if abs(Fs - FsReview) > 1e-6
    warning('Loaded Fs %.3f differs from Step 6 FsModel %.3f. Using loaded Fs.', Fs, FsReview);
    FsReview = Fs;
end

[mu, sig] = get_display_mu_sig(S, opts6, size(dataMat,1));

hdr = ft_read_header(rawFile);
if isfield(hdr, 'orig') && isfield(hdr.orig, 'sfreq')
    fs_hdr = hdr.orig.sfreq;
else
    fs_hdr = hdr.Fs;
end

try
    first_samp = double(hdr.orig.raw.first_samp);
catch
    first_samp = 0;
end

eventSampleLocal = get_candidate_local_samples(Tfull, FsReview, fs_hdr, first_samp);

valid = eventSampleLocal > 1 & eventSampleLocal < size(dataMat,2);
if any(~valid)
    fprintf('Dropping %d events outside recording boundaries.\n', sum(~valid));
    Tfull = Tfull(valid,:);
    eventSampleLocal = eventSampleLocal(valid);
end

if isempty(eventSampleLocal)
    warning('No valid events after boundary check: %s', step6MatFile);
    Tfeedback = Tfull;
else
    dataLite = [];
    dataLite.label = chanLabels(megModelIdx);
    dataLite.fsample = FsReview;
    dataLite.trial = {dataMat(megModelIdx,1:min(size(dataMat,2), round(FsReview)))};
    dataLite.time = {(0:size(dataLite.trial{1},2)-1)/FsReview};

    layout = get_sensor_layout(dataLite, chanLabels(megModelIdx), opts);

    Tfeedback = add_review_support_scores( ...
        Tfull, eventSampleLocal, dataMat, chanLabels, FsReview, ...
        megModelIdx, layout, mu, sig, opts);
end

TfullFeedback = Tfeedback;
save(outMat, 'Tfeedback','TfullFeedback','eventSampleLocal','opts','opts6','rawFile','FsReview','chanLabels','-v7.3');
if opts.writeAutofeedbackTables
    writetable(Tfeedback, outCsv);
    writetable(Tfeedback, outXlsx);
end

fprintf('Saved autofeedback MAT:\n%s\n', outMat);
if opts.writeAutofeedbackTables
    fprintf('Saved autofeedback CSV:\n%s\n', outCsv);
    fprintf('Saved autofeedback XLSX:\n%s\n', outXlsx);
end

summaryRow = make_feedback_summary_row(step6MatFile, Tfeedback, outMat);
end

function rawFile = resolve_raw_file(S, Tfull, opts6)

rawFile = '';

if height(Tfull) > 0 && ismember('rawFile', Tfull.Properties.VariableNames)
    try
        rawFile = char(string(Tfull.rawFile{1}));
    catch
        rawFile = char(string(Tfull.rawFile(1)));
    end
end

if isempty(rawFile) && isfield(S, 'rawFile')
    rawFile = char(string(S.rawFile));
end

if isempty(rawFile) && isfield(opts6, 'rawFile')
    rawFile = char(string(opts6.rawFile));
end

if isempty(rawFile) && isfield(opts6, 'inputFile')
    rawFile = char(string(opts6.inputFile));
end

if isempty(rawFile) && isfield(opts6, 'fifFile')
    rawFile = char(string(opts6.fifFile));
end
end

function Tfull = ensure_review_columns(Tfull)

if ~ismember('reviewLabel', Tfull.Properties.VariableNames)
    Tfull.reviewLabel = nan(height(Tfull),1);
end

if ~ismember('reviewType', Tfull.Properties.VariableNames)
    Tfull.reviewType = repmat({''}, height(Tfull), 1);
end

if ~ismember('reviewNotes', Tfull.Properties.VariableNames)
    Tfull.reviewNotes = repmat({''}, height(Tfull), 1);
end
end

function summaryRow = make_feedback_summary_row(step6MatFile, Tfeedback, outMat)

labels = repmat("", height(Tfeedback), 1);
if height(Tfeedback) > 0 && ismember('pseudoLabel', Tfeedback.Properties.VariableNames)
    labels = string(Tfeedback.pseudoLabel);
end

summaryRow = { ...
    step6MatFile, ...
    height(Tfeedback), ...
    sum(labels == "auto-spike"), ...
    sum(labels == "hard-FP"), ...
    sum(labels == "auto-no-spike"), ...
    sum(labels == "review"), ...
    sum(labels == "human-spike"), ...
    sum(labels == "human-no-spike"), ...
    count_weak_template_high_prob(Tfeedback), ...
    outMat};
end

function [dataMat, chanLabels, Fs] = load_meg_for_review(rawFile, opts, opts6)

cfg = [];
cfg.dataset = rawFile;
cfg.continuous = 'yes';

if isfield(opts, 'reviewLoadChannels')
    cfg.channel = opts.reviewLoadChannels;
else
    cfg.channel = 'MEG';
end

% Match Step 6 display preprocessing if available
if opts.matchStep6Bandpass && isfield(opts6, 'useBandpass') && opts6.useBandpass

    fprintf('Applying display bandpass %.1f-%.1f Hz...\n', ...
        opts6.bpFreq(1), opts6.bpFreq(2));

    cfg.bpfilter   = 'yes';
    cfg.bpfreq     = opts6.bpFreq;
    cfg.bpfilttype = 'but';

    if isfield(opts6, 'bpOrder')
        cfg.bpfiltord = opts6.bpOrder;
    else
        cfg.bpfiltord = 4;
    end

    cfg.bpfiltdir = 'twopass';
end

try
    data = ft_preprocessing(cfg);
catch ME
    warning('Could not load requested review channels. Falling back to MEG only.\n%s', ME.message);

    cfg = [];
    cfg.dataset = rawFile;
    cfg.continuous = 'yes';
    cfg.channel = 'MEG';

    if opts.matchStep6Bandpass && isfield(opts6, 'useBandpass') && opts6.useBandpass
        cfg.bpfilter   = 'yes';
        cfg.bpfreq     = opts6.bpFreq;
        cfg.bpfilttype = 'but';
        cfg.bpfiltord  = opts6.bpOrder;
        cfg.bpfiltdir  = 'twopass';
    end

    data = ft_preprocessing(cfg);
end

Fs = data.fsample;
dataMat = data.trial{1};
chanLabels = data.label(:);
end

function eventSampleLocal = get_candidate_local_samples(Tfull, Fs, fs_hdr, first_samp)

names = Tfull.Properties.VariableNames;

if ismember('refinedSampleLocal', names)
    eventSampleLocal = round(double(Tfull.refinedSampleLocal(:)));

elseif ismember('modelCenterSampleLocal', names)
    eventSampleLocal = round(double(Tfull.modelCenterSampleLocal(:)));

elseif ismember('eventSample', names)
    eventSampleAbs = double(Tfull.eventSample(:));
    eventSampleLocal = round((eventSampleAbs - first_samp) ./ fs_hdr .* Fs) + 1;

elseif ismember('sample', names)
    eventSampleAbs = double(Tfull.sample(:));
    eventSampleLocal = round((eventSampleAbs - first_samp) ./ fs_hdr .* Fs) + 1;

elseif ismember('eventTimeSec', names)
    eventTimeAbs = double(Tfull.eventTimeSec(:));
    eventTimeRel = eventTimeAbs - first_samp ./ fs_hdr;
    eventSampleLocal = round(eventTimeRel .* Fs) + 1;

elseif ismember('time_sec', names)
    eventTimeAbs = double(Tfull.time_sec(:));
    eventTimeRel = eventTimeAbs - first_samp ./ fs_hdr;
    eventSampleLocal = round(eventTimeRel .* Fs) + 1;

else
    error('Could not find event sample/time columns in Tfull.');
end
end

function [mu, sig] = get_display_mu_sig(S, opts6, C)

mu = [];
sig = [];

if isfield(S, 'opts') && isfield(opts6, 'datasetFile') && isfile(opts6.datasetFile)
    [mu, sig] = load_mu_sig(opts6.datasetFile);
end

if isempty(mu) || isempty(sig) || numel(mu) ~= C
    mu = zeros(C,1,'single');
    sig = ones(C,1,'single');
else
    mu = single(mu(:));
    sig = single(sig(:));
end

sig(sig == 0 | isnan(sig)) = 1;
mu(isnan(mu)) = 0;
end

function [mu, sig] = load_mu_sig(datasetFile)

info = whos('-file', datasetFile);
names = {info.name};

if all(ismember({'mu','sig'}, names))
    S = load(datasetFile, 'mu','sig');
    mu = S.mu;
    sig = S.sig;

elseif ismember('dataset', names)
    S = load(datasetFile, 'dataset');
    if isfield(S.dataset,'mu') && isfield(S.dataset,'sig')
        mu = S.dataset.mu;
        sig = S.dataset.sig;
    else
        mu = [];
        sig = [];
    end
else
    mu = [];
    sig = [];
end
end

function txt = label_to_text(v)

if isnan(v)
    txt = 'UNSURE';
elseif v == 1
    txt = 'SPIKE';
elseif v == 0
    txt = 'NO-SPIKE';
else
    txt = 'UNKNOWN';
end
end

function layout = get_sensor_layout(data, chanLabels, opts)

layout = struct();

try
    cfg = [];
    cfg.layout = opts.layoutFile;
    cfg.channel = chanLabels;
    cfg.skipscale = 'yes';
    cfg.skipcomnt = 'yes';

    lay = ft_prepare_layout(cfg, data);

    labels = lay.label(:);
    pos = lay.pos;

    bad = strcmp(labels,'COMNT') | strcmp(labels,'SCALE');
    labels = labels(~bad);
    pos = pos(~bad,:);

    [tf, loc] = ismember(chanLabels, labels);

    layout.label = chanLabels;
    layout.pos = nan(numel(chanLabels),2);
    layout.pos(tf,:) = pos(loc(tf),:);

    miss = ~tf;
    if any(miss)
        warning('%d channels missing from layout. Filling missing channels on circle.', sum(miss));

        theta = linspace(0,2*pi,sum(miss)+1)';
        theta(end) = [];
        layout.pos(miss,:) = [cos(theta), sin(theta)];
    end

catch ME
    warning('Could not prepare FieldTrip layout %s: %s. Using circle fallback.', ...
        opts.layoutFile, ME.message);

    n = numel(chanLabels);
    theta = linspace(0,2*pi,n+1)';
    theta(end) = [];

    layout.label = chanLabels;
    layout.pos = [cos(theta), sin(theta)];
end

p = layout.pos;
p = p - mean(p,1,'omitnan');

mx = max(abs(p), [], 'all');

if mx > 0
    p = p ./ mx;
end

layout.pos = p;
end

function plot_sensor_waveform_map_mbrowse(ax, t, Xz, layout, opts)

if ~isfield(opts, 'sensorMapTimeScale')
    opts.sensorMapTimeScale = 0.12;
end

if ~isfield(opts, 'sensorMapAmpScale')
    opts.sensorMapAmpScale = 0.045;
end

if ~isfield(opts, 'maxSensorWaveforms')
    opts.maxSensorWaveforms = size(Xz,1);
end

if ~isfield(opts, 'sensorMapShowLabels')
    opts.sensorMapShowLabels = true;
end

if ~isfield(opts, 'sensorMapLabelEvery')
    opts.sensorMapLabelEvery = 6;
end

if ~isfield(opts, 'sensorMapLabelFontSize')
    opts.sensorMapLabelFontSize = 5;
end

axes(ax);
cla(ax);

C = size(Xz,1);
% maxSensors = min(opts.maxSensorWaveforms, C);

maxSensors = min(opts.maxSensorWaveforms, C);
if C <= opts.maxSensorWaveforms
    chUse = (1:C)';
else
    score = max(abs(Xz), [], 2);
    [~, ord] = sort(score, 'descend');
    chUse = sort(ord(1:maxSensors));
end

% score = max(abs(Xz), [], 2);
% [~, ord] = sort(score, 'descend');
% chUse = sort(ord(1:maxSensors));

pos = layout.pos(chUse,:);
Xuse = Xz(chUse,:);

ampScale = prctile(abs(Xuse(:)), 98);
if ampScale == 0 || isnan(ampScale)
    ampScale = 1;
end

tNorm = (t - min(t)) ./ (max(t) - min(t));
tNorm = (tNorm - 0.5) * opts.sensorMapTimeScale;

iZero = nearest_idx(t, 0);

hold on;

for ii = 1:numel(chUse)

    x0 = pos(ii,1);
    y0 = pos(ii,2);

    y = Xuse(ii,:);
    y = y - median(y, 'omitnan');
    y = y ./ ampScale;
    y = y * opts.sensorMapAmpScale;

    % waveform
    plot(x0 + tNorm, y0 + y, 'b', 'LineWidth', 0.5);

    % spike-time marker at t = 0
    xCenter = x0 + tNorm(iZero);
    plot([xCenter xCenter], ...
        [y0 - opts.sensorMapAmpScale, y0 + opts.sensorMapAmpScale], ...
        'g', 'LineWidth', 0.5);

    % optional sensor labels
    if opts.sensorMapShowLabels && mod(ii-1, opts.sensorMapLabelEvery) == 0
        if isfield(layout, 'label') && numel(layout.label) >= chUse(ii)
            lab = layout.label{chUse(ii)};
        else
            lab = sprintf('%d', chUse(ii));
        end

        text(x0, y0 + 1.6*opts.sensorMapAmpScale, lab, ...
            'FontSize', opts.sensorMapLabelFontSize, ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom', ...
            'Color','k', ...
            'Interpreter','none');
    end
end

hold off;

axis equal off;
end

function chInfo = get_channel_groups(chanLabels)

labels = upper(string(chanLabels));

isMEG = startsWith(labels, "MEG");

% Neuromag convention:
% MEGxxxx1 = magnetometer
% MEGxxxx2/3 = planar gradiometers
isMag  = isMEG & endsWith(labels, "1");
isGrad = isMEG & (endsWith(labels, "2") | endsWith(labels, "3"));

isECG = contains(labels, "ECG");
isEOG = contains(labels, "EOG");

chInfo.megIdx  = find(isMEG);
chInfo.magIdx  = find(isMag);
chInfo.gradIdx = find(isGrad);
chInfo.ecgIdx  = find(isECG);
chInfo.eogIdx  = find(isEOG);
end

function Tfull = add_review_support_scores( ...
    Tfull, eventSampleLocal, dataMat, chanLabels, FsReview, ...
    megModelIdx, layout, mu, sig, opts)

N = height(Tfull);
spatialClusterScore = nan(N,1);
sharpnessRaw = nan(N,1);
artifactPenalty = nan(N,1);
sharpnessWidthMs = nan(N,1);
singleChannelPenalty = nan(N,1);
ecgCorrScore = nan(N,1);
eogCorrScore = nan(N,1);
regionalityScore = nan(N,1);
bestGfpRegion = strings(N,1);
fieldFocalityScore = nan(N,1);
fieldExtentFrac = nan(N,1);
fieldActiveSensorCount = nan(N,1);
spikeWaveCorr = nan(N,1);
spikeWaveLagMs = nan(N,1);
spikeWaveChan = nan(N,1);
templateSuggestion = repmat({'no-template'}, N, 1);
transientZ = nan(N,1);
transientStrengthScore = nan(N,1);
peakToPeakAmpZ = nan(N,1);
peakToPeakAmpScore = nan(N,1);
sensorSupportCount = nan(N,1);
sensorSupportScore = nan(N,1);
classicTransientScore = nan(N,1);
useSpikeTemplate = isfield(opts, 'spikeTemplate') && isfield(opts, 'tSpikeTemplate') && ...
    ~isempty(opts.spikeTemplate) && ~isempty(opts.tSpikeTemplate);

chInfo = get_channel_groups(chanLabels);

nPre  = round(abs(opts.reviewWinSec(1)) * FsReview);
nPost = round(abs(opts.reviewWinSec(2)) * FsReview);

fprintf('Computing review-support scores for %d candidates...\n', N);

for ii = 1:N

    c = eventSampleLocal(ii);
    idx = (c-nPre):(c+nPost);

    if min(idx) < 1 || max(idx) > size(dataMat,2)
        continue;
    end

    t = ((idx(:) - c) ./ FsReview)';
    XmegRaw = single(dataMat(megModelIdx, idx));

    if numel(mu) == size(XmegRaw,1)
        XmegZ = bsxfun(@rdivide, bsxfun(@minus, XmegRaw, mu), sig);
    else
        XmegZ = robust_display_scale(XmegRaw, 'per_channel', 98, [], 1.0);
    end

    gfp = sqrt(mean(XmegZ.^2, 1));
        [regionGfp, regionNames] = compute_regional_gfp(XmegZ, layout);

    peakMask = t >= opts.peakSearchSec(1) & t <= opts.peakSearchSec(2);
    if any(peakMask)
        peakIdxAll = find(peakMask);
        [~, iLocal] = max(gfp(peakIdxAll));
        iPeak = peakIdxAll(iLocal);
    else
        iPeak = nearest_idx(t, 0);
    end

    amp = abs(XmegZ(:, iPeak));
    spatialClusterScore(ii) = compute_spatial_cluster_score(amp, layout, opts);
    [fieldFocalityScore(ii), fieldExtentFrac(ii), fieldActiveSensorCount(ii)] = compute_field_focality_score(amp);
    [sharpnessRaw(ii), sharpnessWidthMs(ii)] = compute_sharpness_raw(gfp, iPeak, FsReview);
    [artifactPenalty(ii), singleChannelPenalty(ii), ecgCorrScore(ii), eogCorrScore(ii)] = compute_artifact_penalty(XmegZ, gfp, iPeak, dataMat, idx, chInfo);
    [bestGfpRegion(ii), regionalityScore(ii)] = summarize_regional_gfp(regionGfp, regionNames, peakMask);
    [transientZ(ii), transientStrengthScore(ii), peakToPeakAmpZ(ii), peakToPeakAmpScore(ii), ...
        sensorSupportCount(ii), sensorSupportScore(ii), classicTransientScore(ii)] = ...
        compute_classic_transient_metrics(XmegZ, gfp, iPeak, t, FsReview, opts);

    if useSpikeTemplate
        [rBest, lagMs, chBest] = score_spike_wave_template( ...
            XmegZ, t, opts.spikeTemplate, opts.tSpikeTemplate);
        spikeWaveCorr(ii) = rBest;
        spikeWaveLagMs(ii) = lagMs;
        spikeWaveChan(ii) = chBest;

        if isfinite(rBest) && rBest >= opts.spikeTemplateAutoSpikeMinCorr
            templateSuggestion{ii} = 'spike-like';
        elseif isfinite(rBest) && rBest <= opts.spikeTemplateWeakCorr
            templateSuggestion{ii} = 'weak-match';
        elseif isfinite(rBest)
            templateSuggestion{ii} = 'uncertain';
        end
    end
end

Tfull.spatialClusterScore = spatialClusterScore;
Tfull.sharpnessScore = normalize_score_01(sharpnessRaw);
Tfull.sharpnessWidthMs = sharpnessWidthMs;
Tfull.bestGfpRegion = cellstr(bestGfpRegion);
Tfull.regionalityScore = max(0, min(1, regionalityScore));
Tfull.fieldFocalityScore = max(0, min(1, fieldFocalityScore));
Tfull.fieldExtentFrac = fieldExtentFrac;
Tfull.fieldActiveSensorCount = fieldActiveSensorCount;
Tfull.transientZ = transientZ;
Tfull.transientStrengthScore = max(0, min(1, transientStrengthScore));
Tfull.peakToPeakAmpZ = peakToPeakAmpZ;
Tfull.peakToPeakAmpScore = max(0, min(1, peakToPeakAmpScore));
Tfull.sensorSupportCount = sensorSupportCount;
Tfull.sensorSupportScore = max(0, min(1, sensorSupportScore));
Tfull.classicTransientScore = max(0, min(1, classicTransientScore));
Tfull.artifactPenalty = max(0, min(1, artifactPenalty));
Tfull.singleChannelPenalty = max(0, min(1, singleChannelPenalty));
Tfull.ecgCorrScore = max(0, min(1, ecgCorrScore));
Tfull.eogCorrScore = max(0, min(1, eogCorrScore));
Tfull.spikeWaveCorr = spikeWaveCorr;
Tfull.spikeWaveLagMs = spikeWaveLagMs;
Tfull.spikeWaveChan = spikeWaveChan;
Tfull.templateSuggestion = templateSuggestion;

modelProb = nan(N,1);
if ismember('probSpike', Tfull.Properties.VariableNames)
    modelProb = Tfull.probSpike;
end

Tfull.spikeScore = compute_spike_likeness_score( ...
    Tfull.sharpnessScore, Tfull.spatialClusterScore, Tfull.regionalityScore, Tfull.sharpnessWidthMs);
Tfull.artifactScore = compute_artifact_likeness_score( ...
    Tfull.artifactPenalty, Tfull.singleChannelPenalty, Tfull.ecgCorrScore, Tfull.eogCorrScore);
Tfull.reviewAidScore = compute_review_aid_score( ...
    modelProb, Tfull.spatialClusterScore, Tfull.sharpnessScore, Tfull.artifactPenalty);
[Tfull.pseudoLabel, Tfull.feedbackWeight] = assign_automatic_feedback_labels( ...
    modelProb, Tfull.spikeScore, Tfull.artifactScore, Tfull.reviewLabel, Tfull.spikeWaveCorr, Tfull.sharpnessScore, Tfull.fieldFocalityScore);
Tfull.reviewFlags = cellstr(make_review_flags( ...
    Tfull.spatialClusterScore, Tfull.sharpnessScore, Tfull.sharpnessWidthMs, ...
    Tfull.artifactPenalty, Tfull.singleChannelPenalty, Tfull.ecgCorrScore, Tfull.eogCorrScore));

fprintf('Review-support scores added: spatialClusterScore, sharpnessScore, sharpnessWidthMs, artifactPenalty, spikeScore, artifactScore, pseudoLabel, feedbackWeight, reviewAidScore, reviewFlags, spikeWaveCorr, templateSuggestion, fieldFocalityScore, transientStrengthScore, peakToPeakAmpScore, sensorSupportScore, classicTransientScore.\n');
end

function [gfpPlot, gfpName] = select_gfp_trace(gfpGlobal, regionGfp, regionNames, gfpDisplayType)

gfpPlot = gfpGlobal;
gfpName = 'Global';

if nargin < 4 || isempty(gfpDisplayType)
    return;
end

requestedName = char(string(gfpDisplayType));
if strcmpi(requestedName, 'Global')
    return;
end

if isempty(regionGfp) || isempty(regionNames)
    return;
end

regionNameCell = cellstr(regionNames(:));
regionIdx = find(strcmpi(regionNameCell, requestedName), 1, 'first');

if isempty(regionIdx) || regionIdx > size(regionGfp,1)
    return;
end

candidateGfp = regionGfp(regionIdx,:);
if isempty(candidateGfp) || all(~isfinite(candidateGfp))
    return;
end

gfpPlot = candidateGfp;
gfpName = regionNameCell{regionIdx};
end

function [regionGfp, regionNames] = compute_regional_gfp(XmegZ, layout)

regionNames = ["Left"; "Right"; "Anterior"; "Posterior"];
regionGfp = nan(numel(regionNames), size(XmegZ,2));

if isempty(XmegZ) || isempty(layout) || ~isfield(layout, 'pos')
    return;
end

pos = layout.pos;
if size(pos,1) ~= size(XmegZ,1) || size(pos,2) < 2
    return;
end

valid = all(isfinite(pos), 2);
if sum(valid) < 4
    return;
end

x0 = median(pos(valid,1), 'omitnan');
y0 = median(pos(valid,2), 'omitnan');

masks = { ...
    valid & pos(:,1) <= x0, ...
    valid & pos(:,1) >  x0, ...
    valid & pos(:,2) >= y0, ...
    valid & pos(:,2) <  y0};

for rr = 1:numel(masks)
    idx = find(masks{rr});
    if numel(idx) >= 2
        regionGfp(rr,:) = sqrt(mean(XmegZ(idx,:).^2, 1, 'omitnan'));
    end
end
end

function [bestRegion, regionalityScore] = summarize_regional_gfp(regionGfp, regionNames, peakMask)

bestRegion = "";
regionalityScore = NaN;

if isempty(regionGfp) || isempty(regionNames)
    return;
end

if nargin < 3 || isempty(peakMask) || ~any(peakMask)
    peakMask = true(1, size(regionGfp,2));
end

regionPeak = max(regionGfp(:, peakMask), [], 2, 'omitnan');
if isempty(regionPeak) || all(~isfinite(regionPeak))
    return;
end

[bestVal, bestIdx] = max(regionPeak);
if isempty(bestIdx) || ~isfinite(bestVal)
    return;
end

bestRegion = regionNames(bestIdx);
regionalityScore = bestVal ./ (sum(regionPeak, 'omitnan') + eps);
regionalityScore = max(0, min(1, regionalityScore));
end
function score = compute_spatial_cluster_score(amp, layout, opts)

score = NaN;

if isempty(amp) || isempty(layout) || ~isfield(layout, 'pos')
    return;
end

pos = layout.pos;
if size(pos,1) ~= numel(amp) || size(pos,2) < 2
    return;
end

valid = all(isfinite(pos), 2) & isfinite(amp(:));
if sum(valid) < 4
    return;
end

amp = amp(valid);
pos = pos(valid,:);

if ~isfield(opts, 'spatialClusterActivePrctile')
    opts.spatialClusterActivePrctile = 90;
end

if ~isfield(opts, 'spatialClusterNeighborRadius')
    opts.spatialClusterNeighborRadius = 0.25;
end

thr = prctile(amp, opts.spatialClusterActivePrctile);
active = find(amp >= thr);

if numel(active) < 4
    [~, ord] = sort(amp, 'descend');
    active = ord(1:min(4, numel(ord)));
end

p = pos(active,:);
n = size(p,1);
if n < 2
    score = 0;
    return;
end

Dx = bsxfun(@minus, p(:,1), p(:,1)');
Dy = bsxfun(@minus, p(:,2), p(:,2)');
D = sqrt(Dx.^2 + Dy.^2);
D(1:n+1:end) = Inf;

nearest = min(D, [], 2);
neighborScore = mean(nearest <= opts.spatialClusterNeighborRadius);
densityScore = sum(D(:) <= 1.4 * opts.spatialClusterNeighborRadius) ./ max(1, n*(n-1));
densityScore = min(1, densityScore / 0.25);

score = 0.75 * neighborScore + 0.25 * densityScore;
score = max(0, min(1, score));
end

function [focalityScore, extentFrac, activeCount] = compute_field_focality_score(amp)

focalityScore = NaN;
extentFrac = NaN;
activeCount = NaN;

amp = abs(double(amp(:)));
amp = amp(isfinite(amp));

if isempty(amp)
    return;
end

maxAmp = max(amp);
if maxAmp <= 0 || ~isfinite(maxAmp)
    focalityScore = 0;
    extentFrac = 0;
    activeCount = 0;
    return;
end

activeCount = sum(amp >= 0.50 * maxAmp);
extentFrac = activeCount ./ numel(amp);

if extentFrac < 0.02
    focalityScore = 0.0;
elseif extentFrac <= 0.15
    focalityScore = 1.0;
elseif extentFrac <= 0.35
    focalityScore = 1.0 - (extentFrac - 0.15) ./ 0.20;
else
    focalityScore = 0.0;
end

focalityScore = max(0, min(1, focalityScore));
end

function [raw, widthMs] = compute_sharpness_raw(gfp, iPeak, Fs)

g = double(gfp(:));
raw = NaN;
widthMs = NaN;

if isempty(g) || iPeak < 1 || iPeak > numel(g)
    return;
end

baseline = median(g, 'omitnan');
noiseVal = median(abs(g - baseline), 'omitnan');
if noiseVal <= 0 || isnan(noiseVal)
    noiseVal = eps;
end

prominence = g(iPeak) - baseline;
if prominence <= 0 || isnan(prominence)
    raw = 0;
    return;
end

halfLevel = baseline + 0.5 * prominence;
left = iPeak;
while left > 1 && g(left-1) >= halfLevel
    left = left - 1;
end

right = iPeak;
while right < numel(g) && g(right+1) >= halfLevel
    right = right + 1;
end

widthSec = max((right - left + 1) / Fs, 1 / Fs);
widthMs = 1000 * widthSec;
raw = (prominence / noiseVal) / widthSec;
end

function [penalty, singleChannelPenalty, ecgScore, eogScore] = compute_artifact_penalty(XmegZ, gfp, iPeak, dataMat, idx, chInfo)

amp = abs(XmegZ(:, iPeak));
ampSum = sum(amp) + eps;
nEff = (ampSum .^ 2) ./ (sum(amp .^ 2) + eps);
singleChannelPenalty = 1 - min(nEff / 20, 1);

ecgScore = aux_corr_score(dataMat, chInfo.ecgIdx, idx, gfp);
eogScore = aux_corr_score(dataMat, chInfo.eogIdx, idx, gfp);

scores = [singleChannelPenalty, ecgScore, eogScore];
weights = [0.60, 0.25, 0.15];
valid = isfinite(scores);

if ~any(valid)
    penalty = NaN;
else
    penalty = sum(scores(valid) .* weights(valid)) ./ sum(weights(valid));
    penalty = max(0, min(1, penalty));
end
end

function score = aux_corr_score(dataMat, auxIdx, idx, gfp)

score = NaN;

if isempty(auxIdx)
    return;
end

auxIdx = auxIdx(:);
auxIdx = auxIdx(auxIdx >= 1 & auxIdx <= size(dataMat,1));
if isempty(auxIdx)
    return;
end

Xaux = single(dataMat(auxIdx, idx));
Xaux = robust_display_scale(Xaux, 'per_channel', 98, [], 1.0);

cVals = nan(size(Xaux,1),1);
for kk = 1:size(Xaux,1)
    cVals(kk) = safe_abs_corr(gfp(:), double(Xaux(kk,:))');
end

score = max(cVals, [], 'omitnan');
if isempty(score) || isnan(score)
    score = NaN;
else
    score = max(0, min(1, score));
end
end

function c = safe_abs_corr(x, y)

x = double(x(:));
y = double(y(:));
valid = isfinite(x) & isfinite(y);

if sum(valid) < 3
    c = NaN;
    return;
end

x = x(valid) - mean(x(valid));
y = y(valid) - mean(y(valid));
den = sqrt(sum(x.^2) * sum(y.^2));

if den <= 0
    c = NaN;
else
    c = abs(sum(x .* y) / den);
end
end

function spikeScore = compute_spike_likeness_score(sharpScore, spatialScore, regionalityScore, widthMs)

N = numel(sharpScore);
spikeScore = nan(N,1);

widthScore = nan(N,1);
for ii = 1:N
    if isfinite(widthMs(ii))
        if widthMs(ii) >= 20 && widthMs(ii) <= 90
            widthScore(ii) = 1.0;
        elseif widthMs(ii) > 90 && widthMs(ii) <= 150
            widthScore(ii) = 1.0 - (widthMs(ii) - 90) ./ 60;
        elseif widthMs(ii) < 20 && widthMs(ii) >= 5
            widthScore(ii) = (widthMs(ii) - 5) ./ 15;
        else
            widthScore(ii) = 0.0;
        end
        widthScore(ii) = max(0, min(1, widthScore(ii)));
    end
end

for ii = 1:N
    vals = [sharpScore(ii), spatialScore(ii), regionalityScore(ii), widthScore(ii)];
    w = [0.35, 0.30, 0.20, 0.15];
    valid = isfinite(vals);
    if any(valid)
        spikeScore(ii) = sum(vals(valid) .* w(valid)) ./ sum(w(valid));
        spikeScore(ii) = max(0, min(1, spikeScore(ii)));
    end
end
end

function artifactScore = compute_artifact_likeness_score(artifactPenalty, singleChannelPenalty, ecgCorrScore, eogCorrScore)

N = numel(artifactPenalty);
artifactScore = nan(N,1);

for ii = 1:N
    vals = [artifactPenalty(ii), singleChannelPenalty(ii), ecgCorrScore(ii), eogCorrScore(ii)];
    valid = isfinite(vals);
    if any(valid)
        artifactScore(ii) = max(vals(valid));
        artifactScore(ii) = max(0, min(1, artifactScore(ii)));
    end
end
end

function [pseudoLabel, feedbackWeight] = assign_automatic_feedback_labels(modelProb, spikeScore, artifactScore, reviewLabel, spikeWaveCorr, sharpnessScore, fieldFocalityScore)

N = numel(modelProb);
pseudoLabel = repmat("review", N, 1);
feedbackWeight = zeros(N,1);

for ii = 1:N
    if nargin >= 4 && numel(reviewLabel) >= ii && isfinite(reviewLabel(ii))
        if reviewLabel(ii) == 1
            pseudoLabel(ii) = "human-spike";
            feedbackWeight(ii) = 1.0;
        elseif reviewLabel(ii) == 0
            pseudoLabel(ii) = "human-no-spike";
            feedbackWeight(ii) = 1.0;
        end
        continue;
    end

    p = modelProb(ii);
    s = spikeScore(ii);
    a = artifactScore(ii);

    t = NaN;
    if nargin >= 5 && numel(spikeWaveCorr) >= ii
        t = spikeWaveCorr(ii);
    end

    sh = NaN;
    if nargin >= 6 && numel(sharpnessScore) >= ii
        sh = sharpnessScore(ii);
    end

    foc = NaN;
    if nargin >= 7 && numel(fieldFocalityScore) >= ii
        foc = fieldFocalityScore(ii);
    end

    hasTemplate = isfinite(t);
    hasSharpness = isfinite(sh);
    hasFocality = isfinite(foc);

    isAutoSpike = isfinite(p) && isfinite(s) && isfinite(a) && ...
        p >= 0.90 && s >= 0.70 && a <= 0.25 && ...
        (~hasSharpness || sh >= 0.45) && ...
        (~hasFocality || foc >= 0.30) && ...
        (~hasTemplate || t >= 0.60);

    isHardFP = isfinite(p) && isfinite(s) && isfinite(a) && ...
        p >= 0.70 && (s <= 0.35 || a >= 0.60 || (hasTemplate && t <= 0.35));

    isAutoNoSpike = isfinite(p) && isfinite(s) && p <= 0.10 && s <= 0.30 && ...
        (~hasTemplate || t <= 0.35);

    if isAutoSpike
        pseudoLabel(ii) = "auto-spike";
        feedbackWeight(ii) = 0.50;
    elseif isHardFP
        pseudoLabel(ii) = "hard-FP";
        feedbackWeight(ii) = 0.50;
    elseif isAutoNoSpike
        pseudoLabel(ii) = "auto-no-spike";
        feedbackWeight(ii) = 0.50;
    else
        pseudoLabel(ii) = "review";
        feedbackWeight(ii) = 0.0;
    end
end
end
function aid = compute_review_aid_score(modelProb, spatialScore, sharpScore, artifactPenalty)

aid = nan(size(spatialScore));
for ii = 1:numel(aid)
    vals = [modelProb(ii), spatialScore(ii), sharpScore(ii), 1 - artifactPenalty(ii)];
    w = [0.35, 0.25, 0.20, 0.20];
    valid = isfinite(vals);
    if any(valid)
        aid(ii) = sum(vals(valid) .* w(valid)) ./ sum(w(valid));
        aid(ii) = max(0, min(1, aid(ii)));
    end
end
end

function flags = make_review_flags(spatialScore, sharpScore, widthMs, artifactPenalty, singleChannelPenalty, ecgCorrScore, eogCorrScore)

N = numel(spatialScore);
flags = strings(N,1);

for ii = 1:N
    f = strings(0,1);

    if isfinite(spatialScore(ii)) && spatialScore(ii) < 0.25
        f(end+1) = "weakSp";
    end

    if isfinite(sharpScore(ii)) && sharpScore(ii) < 0.25
        f(end+1) = "broad";
    end

    if isfinite(widthMs(ii)) && widthMs(ii) > 150
        f(end+1) = "wide";
    end

    if isfinite(singleChannelPenalty(ii)) && singleChannelPenalty(ii) > 0.45
        f(end+1) = "1ch";
    end

    if isfinite(ecgCorrScore(ii)) && ecgCorrScore(ii) > 0.35
        f(end+1) = "ECG";
    end

    if isfinite(eogCorrScore(ii)) && eogCorrScore(ii) > 0.35
        f(end+1) = "EOG";
    end

    if isfinite(artifactPenalty(ii)) && artifactPenalty(ii) > 0.45
        f(end+1) = "artifact";
    end

    if isempty(f)
        flags(ii) = "";
    else
        flags(ii) = strjoin(f, ',');
    end
end
end
function score = normalize_score_01(raw)

score = nan(size(raw));
valid = isfinite(raw);

if ~any(valid)
    return;
end

lo = prctile(raw(valid), 10);
hi = prctile(raw(valid), 90);

if hi <= lo || isnan(hi) || isnan(lo)
    score(valid) = 0.5;
else
    score(valid) = (raw(valid) - lo) ./ (hi - lo);
    score(valid) = max(0, min(1, score(valid)));
end
end
function idx = select_timecourse_channels(chanLabels, sensorType, layout, opts)

if nargin < 3
    layout = [];
end

if nargin < 4
    opts = struct();
end

ch = get_channel_groups(chanLabels);
sensorTypeNorm = lower(strrep(string(sensorType), '+', '_'));
sensorTypeNorm = strrep(sensorTypeNorm, '-', '_');
sensorTypeNorm = char(sensorTypeNorm);

idx = select_named_montage_channels(chanLabels, sensorType, opts);
if ~isempty(idx)
    idx = unique(idx(:), 'stable');
    return;
end

switch sensorTypeNorm

    case {'mag','magonly','mag_only','magnetometer','magnetometers'}
        idx = ch.magIdx;

    case {'grad','gradonly','grad_only','gradiometer','gradiometers'}
        idx = ch.gradIdx;

    case {'meg','allmeg','all_meg'}
        idx = ch.megIdx;

    case {'mag_ecg','magandecg'}
        idx = [ch.magIdx; ch.ecgIdx];

    case {'meg_ecg','megandecg'}
        idx = [ch.megIdx; ch.ecgIdx];

    case {'ecg'}
        idx = ch.ecgIdx;

    case {'eog'}
        idx = ch.eogIdx;

    case {'all'}
        idx = (1:numel(chanLabels))';

    case {'vertex','central','central_vertex','cz'}
        idx = select_named_montage_channels(chanLabels, 'vertex', opts);
        if isempty(idx)
            idx = select_layout_region_channels(chanLabels, layout, ch.magIdx, 'vertex');
        end

    case {'left_temporal','lefttemporal','lt','left_temp'}
        idx = select_named_montage_channels(chanLabels, 'left_temporal', opts);
        if isempty(idx)
            idx = select_layout_region_channels(chanLabels, layout, ch.magIdx, 'left_temporal');
        end

    case {'right_temporal','righttemporal','rt','right_temp'}
        idx = select_named_montage_channels(chanLabels, 'right_temporal', opts);
        if isempty(idx)
            idx = select_layout_region_channels(chanLabels, layout, ch.magIdx, 'right_temporal');
        end

    case {'frontal','front'}
        idx = select_named_montage_channels(chanLabels, 'frontal', opts);
        if isempty(idx)
            idx = select_layout_region_channels(chanLabels, layout, ch.magIdx, 'frontal');
        end

    case {'posterior','occipital','back'}
        idx = select_named_montage_channels(chanLabels, 'posterior', opts);
        if isempty(idx)
            idx = select_layout_region_channels(chanLabels, layout, ch.magIdx, 'posterior');
        end

    otherwise
        warning('Unknown montage/sensor type: %s. Using MAG.', sensorType);
        idx = ch.magIdx;
end

if isfield(opts, 'timeCourseAppendECGToMontages') && opts.timeCourseAppendECGToMontages
    isRegional = ismember(sensorTypeNorm, { ...
        'vertex','central','central_vertex','cz', ...
        'left_temporal','lefttemporal','lt','left_temp', ...
        'right_temporal','righttemporal','rt','right_temp', ...
        'frontal','front','posterior','occipital','back'});

    if isRegional
        idx = [idx(:); ch.ecgIdx(:)];
    end
end

idx = unique(idx(:), 'stable');
end

function idx = select_named_montage_channels(chanLabels, montageName, opts)

idx = [];

if ~isfield(opts, 'timeCourseMontageLabels')
    return;
end

montageField = matlab.lang.makeValidName(char(montageName));

if ~isfield(opts.timeCourseMontageLabels, montageField)
    return;
end

wanted = opts.timeCourseMontageLabels.(montageField);

if isempty(wanted)
    return;
end

wanted = upper(strtrim(string(wanted(:))));
available = upper(strtrim(string(chanLabels(:))));

[tf, loc] = ismember(wanted, available);
idx = loc(tf);
idx = idx(:);

if any(~tf)
    missing = wanted(~tf);
    fprintf('Montage %s: %d/%d requested sensors missing from loaded data.\n', ...
        montageField, numel(missing), numel(wanted));
end
end

function idx = select_layout_region_channels(chanLabels, layout, fallbackIdx, regionName)

idx = [];

if isempty(layout) || ~isstruct(layout) || ~isfield(layout, 'label') || ~isfield(layout, 'pos')
    idx = fallbackIdx;
    return;
end

layoutLabels = string(layout.label(:));
pos = layout.pos;

if isempty(layoutLabels) || isempty(pos) || size(pos,2) < 2
    idx = fallbackIdx;
    return;
end

[tf, loc] = ismember(layoutLabels, string(chanLabels(:)));

if ~any(tf)
    idx = fallbackIdx;
    return;
end

x = pos(:,1);
y = pos(:,2);

switch lower(regionName)

    case 'vertex'
        r = sqrt(x.^2 + y.^2);
        mask = r <= 0.48;

    case 'left_temporal'
        mask = x < -0.35 & abs(y) <= 0.65;

    case 'right_temporal'
        mask = x > 0.35 & abs(y) <= 0.65;

    case 'frontal'
        mask = y > 0.25;

    case 'posterior'
        mask = y < -0.25;

    otherwise
        mask = false(size(x));
end

idx = loc(tf & mask);
idx = idx(:);
idx = intersect(idx, fallbackIdx(:), 'stable');

if isempty(idx)
    warning('Montage %s selected no channels. Falling back to MAG.', regionName);
    idx = fallbackIdx;
end
end

function Xdisp = robust_display_scale(Xraw, scaleMode, pct, manualScale, ampMultiplier)

Xraw = single(Xraw);

if nargin < 2 || isempty(scaleMode)
    scaleMode = 'per_channel';
end

if nargin < 3 || isempty(pct)
    pct = 98;
end

if nargin < 4
    manualScale = [];
end

if nargin < 5 || isempty(ampMultiplier)
    ampMultiplier = 1.0;
end

X = Xraw;

% Remove median per channel for display
X = bsxfun(@minus, X, median(X, 2, 'omitnan'));

switch lower(scaleMode)

    case 'per_channel'

        scaleVal = prctile(abs(X), pct, 2);
        scaleVal(scaleVal == 0 | isnan(scaleVal)) = 1;
        Xdisp = bsxfun(@rdivide, X, scaleVal);

    case 'global'

        scaleVal = prctile(abs(X(:)), pct);
        if scaleVal == 0 || isnan(scaleVal)
            scaleVal = 1;
        end
        Xdisp = X ./ scaleVal;

    case 'manual'

        if isempty(manualScale) || manualScale == 0
            error('manualScale must be non-empty when scaleMode = manual.');
        end
        Xdisp = X ./ manualScale;

    otherwise

        warning('Unknown scaleMode=%s. Using per_channel.', scaleMode);
        scaleVal = prctile(abs(X), pct, 2);
        scaleVal(scaleVal == 0 | isnan(scaleVal)) = 1;
        Xdisp = bsxfun(@rdivide, X, scaleVal);
end

Xdisp = Xdisp .* ampMultiplier;
end

function plot_selected_timecourses(ax, t, Xdisp, labels, iEvent, nEvents, probTxt, labelTxt, opts)

axes(ax);
cla(ax);

nShow = size(Xdisp,1);
offset = opts.timeCourseOffset;

yBase = zeros(nShow,1);

hold on;

for kk = 1:nShow

    yBase(kk) = offset*(nShow-kk);
    y = Xdisp(kk,:) + yBase(kk);

    lab = upper(string(labels{kk}));

    if contains(lab, "ECG")
        plot(t, y, 'r', 'LineWidth', 1.0);
    else
        plot(t, y, 'b', 'LineWidth', 0.6);
    end
end

xline(0, 'g', 'LineWidth', 1.5);

hold off;

xlabel('Time around event (s)');
ylabel(sprintf('%s channels', opts.timeCourseSensorType));

title(sprintf('Event %d/%d%s | label=%s | %s', ...
    iEvent, nEvents, probTxt, labelTxt, opts.timeCourseSensorType), ...
    'Interpreter','none');

grid on;
axis tight;



% Add y-axis sensor labels
if isfield(opts, 'timeCourseShowYLabels') && opts.timeCourseShowYLabels

    if ~isfield(opts, 'timeCourseYLabelEvery')
        opts.timeCourseYLabelEvery = 5;
    end

    if ~isfield(opts, 'timeCourseLabelFontSize')
        opts.timeCourseLabelFontSize = 6;
    end

    tickIdx = 1:opts.timeCourseYLabelEvery:nShow;

    % Always label ECG channels if present
    isEcg = contains(upper(string(labels)), "ECG");
    tickIdx = unique([tickIdx(:); find(isEcg(:))], 'stable');

    % MATLAB yticks must be increasing.
    tickVals = yBase(tickIdx);
    tickLabs = labels(tickIdx);

    [tickValsSorted, ordTick] = sort(tickVals, 'ascend');
    tickLabsSorted = tickLabs(ordTick);

    yticks(ax, tickValsSorted);
    yticklabels(ax, tickLabsSorted);

    set(ax, 'FontSize', opts.timeCourseLabelFontSize);
end
end

function idx = nearest_idx(t, val)

[~, idx] = min(abs(t - val));
end


function idx = select_sensor_map_channels(chanLabels, sensorType)

labels = upper(string(chanLabels));
isMEG = startsWith(labels, "MEG");

% Neuromag convention:
% MEGxxxx1 = magnetometer
% MEGxxxx2/3 = planar gradiometers
isMag  = isMEG & endsWith(labels, "1");
isGrad = isMEG & (endsWith(labels, "2") | endsWith(labels, "3"));

switch lower(sensorType)

    case {'mag','magnetometer','magnetometers'}
        idx = find(isMag);

    case {'grad','gradiometer','gradiometers'}
        idx = find(isGrad);

    case {'meg','allmeg','all_meg'}
        idx = find(isMEG);

    otherwise
        warning('Unknown sensorMapSensorType=%s. Using MAG.', sensorType);
        idx = find(isMag);
end

idx = idx(:);
end



function [transientZ, transientScore, p2pZ, p2pScore, supportCount, supportScore, classicScore] = compute_classic_transient_metrics(XmegZ, gfp, iPeak, t, Fs, opts)

transientZ = NaN;
transientScore = NaN;
p2pZ = NaN;
p2pScore = NaN;
supportCount = NaN;
supportScore = NaN;
classicScore = NaN;

if isempty(XmegZ) || isempty(gfp) || isempty(t) || iPeak < 1 || iPeak > size(XmegZ,2)
    return;
end

if ~isfield(opts, 'classicMetricEventWinSec') || isempty(opts.classicMetricEventWinSec)
    opts.classicMetricEventWinSec = [-0.08 0.08];
end
if ~isfield(opts, 'classicMetricBaselineGapSec') || isempty(opts.classicMetricBaselineGapSec)
    opts.classicMetricBaselineGapSec = [-0.20 0.20];
end
if ~isfield(opts, 'classicTransientZLow') || isempty(opts.classicTransientZLow)
    opts.classicTransientZLow = 3;
end
if ~isfield(opts, 'classicTransientZHigh') || isempty(opts.classicTransientZHigh)
    opts.classicTransientZHigh = 8;
end
if ~isfield(opts, 'classicP2PZLow') || isempty(opts.classicP2PZLow)
    opts.classicP2PZLow = 4;
end
if ~isfield(opts, 'classicP2PZHigh') || isempty(opts.classicP2PZHigh)
    opts.classicP2PZHigh = 12;
end
if ~isfield(opts, 'classicSupportZMin') || isempty(opts.classicSupportZMin)
    opts.classicSupportZMin = 3;
end
if ~isfield(opts, 'classicSupportGoodN') || isempty(opts.classicSupportGoodN)
    opts.classicSupportGoodN = 12;
end
if ~isfield(opts, 'classicSupportBroadFrac') || isempty(opts.classicSupportBroadFrac)
    opts.classicSupportBroadFrac = 0.35;
end

eventMask = t >= opts.classicMetricEventWinSec(1) & t <= opts.classicMetricEventWinSec(2);
if nnz(eventMask) < max(3, round(0.03 * Fs))
    eventMask = abs(t) <= 0.10;
end
baseMask = t < opts.classicMetricBaselineGapSec(1) | t > opts.classicMetricBaselineGapSec(2);
if nnz(baseMask) < 10
    baseMask = ~eventMask;
end
if nnz(baseMask) < 5 || ~any(eventMask)
    return;
end

g = double(gfp(:));
gBase = g(baseMask(:));
gBase = gBase(isfinite(gBase));
if numel(gBase) < 5
    return;
end
base = median(gBase, 'omitnan');
noiseVal = 1.4826 * median(abs(gBase - base), 'omitnan');
if ~isfinite(noiseVal) || noiseVal <= 0
    noiseVal = std(gBase, 0, 'omitnan');
end
if ~isfinite(noiseVal) || noiseVal <= 0
    noiseVal = eps;
end
transientZ = (g(iPeak) - base) ./ noiseVal;
transientScore = score_from_range(transientZ, opts.classicTransientZLow, opts.classicTransientZHigh);

[~, chPeak] = max(abs(XmegZ(:, iPeak)));
wEvent = double(XmegZ(chPeak, eventMask));
wBase = double(XmegZ(chPeak, baseMask));
wEvent = wEvent(isfinite(wEvent));
wBase = wBase(isfinite(wBase));
if numel(wEvent) >= 3 && numel(wBase) >= 5
    p2p = max(wEvent) - min(wEvent);
    wMed = median(wBase, 'omitnan');
    wNoise = 1.4826 * median(abs(wBase - wMed), 'omitnan');
    if ~isfinite(wNoise) || wNoise <= 0
        wNoise = std(wBase, 0, 'omitnan');
    end
    if ~isfinite(wNoise) || wNoise <= 0
        wNoise = eps;
    end
    p2pZ = p2p ./ wNoise;
    p2pScore = score_from_range(p2pZ, opts.classicP2PZLow, opts.classicP2PZHigh);
end

Xbase = double(XmegZ(:, baseMask));
if size(Xbase,2) >= 5
    medCh = median(Xbase, 2, 'omitnan');
    noiseCh = 1.4826 * median(abs(bsxfun(@minus, Xbase, medCh)), 2, 'omitnan');
    fallback = std(Xbase, 0, 2, 'omitnan');
    bad = ~isfinite(noiseCh) | noiseCh <= 0;
    noiseCh(bad) = fallback(bad);
    noiseCh(~isfinite(noiseCh) | noiseCh <= 0) = eps;
    peakZ = abs((double(XmegZ(:, iPeak)) - medCh) ./ noiseCh);
    peakZ = peakZ(isfinite(peakZ));
    supportCount = sum(peakZ >= opts.classicSupportZMin);
    supportScore = min(1, supportCount ./ opts.classicSupportGoodN);
    supportFrac = supportCount ./ max(1, size(XmegZ,1));
    if supportFrac > opts.classicSupportBroadFrac
        broadPenalty = max(0, 1 - (supportFrac - opts.classicSupportBroadFrac) ./ max(eps, 1 - opts.classicSupportBroadFrac));
        supportScore = supportScore .* broadPenalty;
    end
end

vals = [transientScore, p2pScore, supportScore];
w = [0.45, 0.30, 0.25];
valid = isfinite(vals);
if any(valid)
    classicScore = sum(vals(valid) .* w(valid)) ./ sum(w(valid));
    classicScore = max(0, min(1, classicScore));
end
end

function y = score_from_range(x, lowVal, highVal)
y = NaN;
if ~isfinite(x) || ~isfinite(lowVal) || ~isfinite(highVal) || highVal <= lowVal
    return;
end
y = (x - lowVal) ./ (highVal - lowVal);
y = max(0, min(1, y));
end

function n = count_weak_template_high_prob(Tfeedback)

n = 0;
if height(Tfeedback) == 0
    return;
end
if ~ismember('probSpike', Tfeedback.Properties.VariableNames) || ...
        ~ismember('spikeWaveCorr', Tfeedback.Properties.VariableNames)
    return;
end
p = Tfeedback.probSpike;
t = Tfeedback.spikeWaveCorr;
n = sum(isfinite(p) & isfinite(t) & p >= 0.70 & t <= 0.35);
end

function [rBest, lagMs, chBest, wBest] = score_spike_wave_template(Xi, t, spikeTemplate, tTemplate)

peakWin = [-0.04 0.04];
maxLagSec = 0.020;

rBest = nan;
lagMs = nan;
chBest = nan;
wBest = nan(size(tTemplate));

if isempty(Xi) || isempty(t)
    return;
end

peakIdx = find(t >= peakWin(1) & t <= peakWin(2));
if isempty(peakIdx)
    return;
end

gfp = sqrt(mean(Xi.^2, 1));
[~, kRel] = max(gfp(peakIdx));
kPeak = peakIdx(kRel);

[~, chBest] = max(abs(Xi(:, kPeak)));
w = interp1(t, Xi(chBest,:), tTemplate, 'linear', nan);

[~, zeroRel] = min(abs(tTemplate));
if ~isnan(w(zeroRel)) && w(zeroRel) < 0
    w = -w;
end

good = isfinite(w);
if nnz(good) < 5
    return;
end

scale = max(abs(w(good)));
if scale <= 0
    return;
end
w = w ./ scale;

tmpl = spikeTemplate(:)';
tmplGood = isfinite(tmpl);

dt = median(diff(tTemplate));
maxLagSamp = round(maxLagSec / dt);

for lag = -maxLagSamp:maxLagSamp
    ws = shift_with_nan(w, lag);
    ok = isfinite(ws) & tmplGood;
    if nnz(ok) < 5
        continue;
    end
    r = corr(ws(ok)', tmpl(ok)');
    if isnan(r)
        continue;
    end
    if isnan(rBest) || r > rBest
        rBest = r;
        lagMs = lag * dt * 1000;
        wBest = ws;
    end
end
end

function y = shift_with_nan(x, shift)
y = nan(size(x));
if shift == 0
    y = x;
elseif shift > 0
    y((1+shift):end) = x(1:(end-shift));
else
    shift = abs(shift);
    y(1:(end-shift)) = x((1+shift):end);
end
end
