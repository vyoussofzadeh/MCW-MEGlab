function Step8h_Build_Feedback_Training_Table(feedbackPattern, feedbackDir, outPrefix, balanceOpts)
%% ------------------------------------------------------------------------
% Step8_Build_Feedback_Training_Table.m
%
% Build one training-feedback table from Step7b *_autofeedback.mat files.
%
% Usage:
%   feedbackDir = '/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500';
%   Step8_Build_Feedback_Training_Table('*_autofeedback.mat', feedbackDir);
%
% Outputs:
%   <outPrefix>_all.csv
%   <outPrefix>_train.csv
%   <outPrefix>_train_balanced.csv
%   <outPrefix>_file_summary.csv
%   <outPrefix>.mat
%
% Training label rule:
%   human reviewLabel == 1       -> trainLabel = 1, trainWeight = 1.0
%   human reviewLabel == 0       -> trainLabel = 0, trainWeight = 1.0
%   pseudoLabel == auto-spike    -> trainLabel = 1 only when strict quality filters pass
%   pseudoLabel == hard-FP       -> trainLabel = 0, trainWeight = feedbackWeight
%   pseudoLabel == auto-no-spike -> trainLabel = 0, trainWeight = feedbackWeight
%   everything else              -> ignored for training
%
% Default auto-spike pseudo-positive filters:
%   spikeScore >= 0.70, classicTransientScore/classic shape >= 0.60,
%   artifactScore <= 0.30, and gfpDuplicateKeep == true when available.
% Balanced output rule:
%   Keeps all negatives and human labels, then downsamples auto-spike rows
%   to balanceOpts.targetWeightedSpikeToNoSpike, default 2.0.
% -------------------------------------------------------------------------

clc;

if nargin < 1 || isempty(feedbackPattern)
    feedbackPattern = '*_autofeedback.mat';
end

if nargin < 2 || isempty(feedbackDir)
    feedbackDir = pwd;
end

if nargin < 3 || isempty(outPrefix)
    outPrefix = fullfile(feedbackDir, 'Step8_feedback_training_table');
elseif ~contains(outPrefix, filesep)
    outPrefix = fullfile(feedbackDir, outPrefix);
end

if nargin < 4 || isempty(balanceOpts)
    balanceOpts = struct();
end
balanceOpts = default_balance_opts(balanceOpts);

L = dir(fullfile(feedbackDir, feedbackPattern));
if isempty(L)
    error('No autofeedback MAT files found:\n%s', fullfile(feedbackDir, feedbackPattern));
end

feedbackFiles = fullfile({L.folder}, {L.name})';

fprintf('\nFound %d autofeedback files.\n', numel(feedbackFiles));
fprintf('Auto-spike pseudo-positive filter: %s | spikeScore>=%.2f | classicShape>=%.2f | artifactScore<=%.2f | require gfpDuplicateKeep=%d\n', ...
    on_off_text(balanceOpts.useStrictAutoSpikeFilters), ...
    balanceOpts.autoSpikeScoreMin, balanceOpts.autoSpikeClassicMin, ...
    balanceOpts.autoSpikeArtifactMax, balanceOpts.autoSpikeRequireGfpDuplicateKeep);

fprintf('Transient-Z filter: %s', ...
    on_off_text(balanceOpts.useAutoSpikeTransientZFilter));

if balanceOpts.useAutoSpikeTransientZFilter
    fprintf(' | transientZ>=%.2f\n', ...
        balanceOpts.autoSpikeTransientZMin);
else
    fprintf(' | retained for analysis only\n');
end

TfeedbackAll = [];
TfileSummary = [];

for ff = 1:numel(feedbackFiles)
    fprintf('[%03d/%03d] %s\n', ff, numel(feedbackFiles), feedbackFiles{ff});

    S = load(feedbackFiles{ff});
    T = get_feedback_table_from_mat(S, feedbackFiles{ff});

    eventSampleLocal = [];
    if isfield(S, 'eventSampleLocal')
        eventSampleLocal = S.eventSampleLocal;
    end

    rawFile = "";
    if isfield(S, 'rawFile')
        rawFile = string(S.rawFile);
    end

    Tone = make_feedback_rows(T, feedbackFiles{ff}, eventSampleLocal, rawFile, balanceOpts);
    ToneSummary = summarize_feedback_table(Tone, feedbackFiles{ff});

    if isempty(TfeedbackAll)
        TfeedbackAll = Tone;
    else
        TfeedbackAll = [TfeedbackAll; Tone]; %#ok<AGROW>
    end

    if isempty(TfileSummary)
        TfileSummary = ToneSummary;
    else
        TfileSummary = [TfileSummary; ToneSummary]; %#ok<AGROW>
    end
end

Ttrain = TfeedbackAll(TfeedbackAll.useForTraining, :);
[Tbalanced, balanceSummary] = make_balanced_training_table(Ttrain, balanceOpts);

overallSummary = summarize_feedback_table(TfeedbackAll, "ALL_FILES");

outAllCsv = [outPrefix '_all.csv'];
outTrainCsv = [outPrefix '_train.csv'];
outBalancedCsv = [outPrefix '_train_balanced.csv'];
outSummaryCsv = [outPrefix '_file_summary.csv'];
outMat = [outPrefix '.mat'];

writetable(TfeedbackAll, outAllCsv);
writetable(Ttrain, outTrainCsv);
writetable(Tbalanced, outBalancedCsv);
writetable([TfileSummary; overallSummary], outSummaryCsv);

try
    writetable(TfeedbackAll, [outPrefix '_all.xlsx']);
    writetable(Ttrain, [outPrefix '_train.xlsx']);
    writetable(Tbalanced, [outPrefix '_train_balanced.xlsx']);
    writetable([TfileSummary; overallSummary], [outPrefix '_file_summary.xlsx']);
catch ME
    warning('Could not write XLSX outputs. CSV/MAT outputs were still saved.\n%s', ME.message);
end

save(outMat, 'TfeedbackAll', 'Ttrain', 'Tbalanced', 'TfileSummary', ...
    'overallSummary', 'balanceSummary', 'balanceOpts', ...
    'feedbackFiles', 'feedbackPattern', 'feedbackDir', '-v7.3');

fprintf('\nSaved all-row audit table:\n%s\n', outAllCsv);
fprintf('Saved train-only table:\n%s\n', outTrainCsv);
fprintf('Saved balanced train table:\n%s\n', outBalancedCsv);
fprintf('Saved file summary:\n%s\n', outSummaryCsv);
fprintf('Saved MAT:\n%s\n', outMat);

fprintf('\nTraining rows: %d / %d\n', height(Ttrain), height(TfeedbackAll));
fprintf('Auto-spike candidates: %d | accepted: %d | filtered out: %d\n', ...
    sum(TfeedbackAll.autoSpikeCandidate), ...
    sum(TfeedbackAll.autoSpikeCandidate & TfeedbackAll.autoSpikeQualityPass), ...
    sum(TfeedbackAll.labelSource == "auto-spike-filtered-out"));
fprintf('Training spikes: %d | no-spikes: %d\n', ...
    sum(Ttrain.trainLabel == 1), sum(Ttrain.trainLabel == 0));
fprintf('Weighted spikes: %.1f | weighted no-spikes: %.1f\n', ...
    sum(Ttrain.trainWeight(Ttrain.trainLabel == 1)), ...
    sum(Ttrain.trainWeight(Ttrain.trainLabel == 0)));

fprintf('\nBalanced training rows: %d / %d\n', height(Tbalanced), height(Ttrain));
fprintf('Balanced spikes: %d | no-spikes: %d\n', ...
    sum(Tbalanced.trainLabel == 1), sum(Tbalanced.trainLabel == 0));
fprintf('Balanced weighted spikes: %.1f | weighted no-spikes: %.1f\n', ...
    sum(Tbalanced.trainWeight(Tbalanced.trainLabel == 1)), ...
    sum(Tbalanced.trainWeight(Tbalanced.trainLabel == 0)));
fprintf('Balanced target weighted spike:no-spike = %.2f:1\n', ...
    balanceOpts.targetWeightedSpikeToNoSpike);
end


function opts = default_balance_opts(opts)

if ~isfield(opts, 'useAutoSpikeTransientZFilter') || ...
        isempty(opts.useAutoSpikeTransientZFilter)
    opts.useAutoSpikeTransientZFilter = false;
end

if ~isfield(opts, 'autoSpikeTransientZMin') || ...
        isempty(opts.autoSpikeTransientZMin)
    opts.autoSpikeTransientZMin = NaN;
end

if ~isfield(opts, 'targetWeightedSpikeToNoSpike') || isempty(opts.targetWeightedSpikeToNoSpike)
    opts.targetWeightedSpikeToNoSpike = 2.0;
end

if ~isfield(opts, 'randomSeed') || isempty(opts.randomSeed)
    opts.randomSeed = 13;
end

if ~isfield(opts, 'keepAllHuman') || isempty(opts.keepAllHuman)
    opts.keepAllHuman = true;
end

if ~isfield(opts, 'keepAllNegatives') || isempty(opts.keepAllNegatives)
    opts.keepAllNegatives = true;
end

if ~isfield(opts, 'downsampleAutoSpike') || isempty(opts.downsampleAutoSpike)
    opts.downsampleAutoSpike = true;
end

if ~isfield(opts, 'useStrictAutoSpikeFilters') || isempty(opts.useStrictAutoSpikeFilters)
    opts.useStrictAutoSpikeFilters = true;
end

if ~isfield(opts, 'autoSpikeScoreMin') || isempty(opts.autoSpikeScoreMin)
    opts.autoSpikeScoreMin = 0.70;
end

if ~isfield(opts, 'autoSpikeClassicMin') || isempty(opts.autoSpikeClassicMin)
    opts.autoSpikeClassicMin = 0.60;
end

if ~isfield(opts, 'autoSpikeArtifactMax') || isempty(opts.autoSpikeArtifactMax)
    opts.autoSpikeArtifactMax = 0.30;
end

if ~isfield(opts, 'autoSpikeRequireGfpDuplicateKeep') || isempty(opts.autoSpikeRequireGfpDuplicateKeep)
    opts.autoSpikeRequireGfpDuplicateKeep = true;
end
end

function [Tbalanced, balanceSummary] = make_balanced_training_table(Ttrain, balanceOpts)

if isempty(Ttrain) || height(Ttrain) == 0
    Tbalanced = Ttrain;
    balanceSummary = summarize_feedback_table(Tbalanced, "BALANCED_TRAIN");
    balanceSummary.targetWeightedSpikeToNoSpike = balanceOpts.targetWeightedSpikeToNoSpike;
    balanceSummary.randomSeed = balanceOpts.randomSeed;
    return;
end

labelSource = string(Ttrain.labelSource);
trainLabel = Ttrain.trainLabel;
rawWeight = Ttrain.trainWeight;
rawWeight(~isfinite(rawWeight) | rawWeight < 0) = 0;

negativeIdx = trainLabel == 0;
humanIdx = startsWith(labelSource, "human-");
autoSpikeIdx = trainLabel == 1 & labelSource == "auto-spike";
protectedSpikeIdx = trainLabel == 1 & ~autoSpikeIdx;

keepIdx = false(height(Ttrain), 1);

if balanceOpts.keepAllNegatives
    keepIdx = keepIdx | negativeIdx;
end

if balanceOpts.keepAllHuman
    keepIdx = keepIdx | humanIdx;
end

keepIdx = keepIdx | protectedSpikeIdx;

if ~balanceOpts.downsampleAutoSpike
    keepIdx = keepIdx | autoSpikeIdx;
else
    noSpikeWeight = sum(rawWeight(keepIdx & trainLabel == 0));
    targetSpikeWeight = balanceOpts.targetWeightedSpikeToNoSpike * noSpikeWeight;
    protectedSpikeWeight = sum(rawWeight(keepIdx & trainLabel == 1));
    remainingSpikeWeight = targetSpikeWeight - protectedSpikeWeight;

    poolIdx = find(autoSpikeIdx & ~keepIdx);
    if remainingSpikeWeight > 0 && ~isempty(poolIdx)
        rng(balanceOpts.randomSeed);
        poolIdx = poolIdx(randperm(numel(poolIdx)));
        poolW = rawWeight(poolIdx);
        poolW(~isfinite(poolW) | poolW <= 0) = 0.5;
        cw = cumsum(poolW);

        nTake = find(cw <= remainingSpikeWeight, 1, 'last');
        if isempty(nTake)
            nTake = 0;
        end

        if nTake < numel(poolIdx)
            currentWeight = 0;
            if nTake > 0
                currentWeight = cw(nTake);
            end
            nextWeight = cw(nTake + 1);
            if abs(nextWeight - remainingSpikeWeight) < abs(currentWeight - remainingSpikeWeight)
                nTake = nTake + 1;
            end
        end

        if nTake > 0
            keepIdx(poolIdx(1:nTake)) = true;
        end
    end
end

Tbalanced = Ttrain(keepIdx, :);
balanceSummary = summarize_feedback_table(Tbalanced, "BALANCED_TRAIN");
balanceSummary.targetWeightedSpikeToNoSpike = balanceOpts.targetWeightedSpikeToNoSpike;
balanceSummary.randomSeed = balanceOpts.randomSeed;
end

function T = get_feedback_table_from_mat(S, matFile)

if isfield(S, 'Tfeedback')
    T = S.Tfeedback;
elseif isfield(S, 'TfullFeedback')
    T = S.TfullFeedback;
elseif isfield(S, 'Treviewed')
    T = S.Treviewed;
elseif isfield(S, 'Tfull')
    T = S.Tfull;
else
    error('No feedback table found in MAT file:\n%s', matFile);
end

if ~istable(T)
    error('Feedback variable is not a table in MAT file:\n%s', matFile);
end
end

function Tone = make_feedback_rows(T, feedbackFile, eventSampleLocal, rawFileFromMat, opts)

if nargin < 5 || isempty(opts)
    opts = default_balance_opts(struct());
end

N = height(T);

reviewLabel = get_numeric_col(T, 'reviewLabel', nan(N,1));
pseudoLabel = get_string_col(T, 'pseudoLabel', repmat("review", N, 1));
pseudoLabelNorm = lower(strtrim(pseudoLabel));
feedbackWeight = get_numeric_col(T, 'feedbackWeight', zeros(N,1));
transientZForFilter = get_numeric_col(T, ...
    {'transientZ', ...
    'transientZScore', ...
    'classicTransientZ', ...
    'transient_z'}, ...
    nan(N,1));

trainLabel = nan(N,1);
trainWeight = zeros(N,1);
useForTraining = false(N,1);
labelSource = repmat("ignore", N, 1);

humanSpike = isfinite(reviewLabel) & reviewLabel == 1;
humanNoSpike = isfinite(reviewLabel) & reviewLabel == 0;
autoSpike = pseudoLabelNorm == "auto-spike";
hardFP = pseudoLabelNorm == "hard-fp";
autoNoSpike = pseudoLabelNorm == "auto-no-spike";

spikeScoreForFilter = get_numeric_col(T, {'spikeScore','Spk'}, nan(N,1));
artifactScoreForFilter = get_numeric_col(T, {'artifactScore','Art'}, nan(N,1));
classicScoreForFilter = get_numeric_col(T, {'classicTransientScore','classicShapeScore','classicScore','Classic'}, nan(N,1));
gfpDuplicateKeep = get_logical_col(T, {'gfpDuplicateKeep','duplicateKeep'}, true(N,1));

autoSpikeQualityPass = autoSpike;
autoSpikeFilterReason = repmat("", N, 1);
if opts.useStrictAutoSpikeFilters
    % passSpikeScore = isfinite(spikeScoreForFilter) & spikeScoreForFilter >= opts.autoSpikeScoreMin;
    % passArtifactScore = isfinite(artifactScoreForFilter) & artifactScoreForFilter <= opts.autoSpikeArtifactMax;
    % passClassicScore = isfinite(classicScoreForFilter) & classicScoreForFilter >= opts.autoSpikeClassicMin;
    % if opts.autoSpikeRequireGfpDuplicateKeep
    %     passDuplicate = logical(gfpDuplicateKeep);
    % else
    %     passDuplicate = true(N,1);
    % end
    %
    % autoSpikeQualityPass = autoSpike & passSpikeScore & passArtifactScore & passClassicScore & passDuplicate;

    passSpikeScore = ...
        isfinite(spikeScoreForFilter) & ...
        spikeScoreForFilter >= opts.autoSpikeScoreMin;

    passArtifactScore = ...
        isfinite(artifactScoreForFilter) & ...
        artifactScoreForFilter <= opts.autoSpikeArtifactMax;

    passClassicScore = ...
        isfinite(classicScoreForFilter) & ...
        classicScoreForFilter >= opts.autoSpikeClassicMin;

    if opts.useAutoSpikeTransientZFilter
        assert(isfinite(opts.autoSpikeTransientZMin), ...
            ['autoSpikeTransientZMin must be finite when ' ...
            'the transient-Z filter is enabled.']);

        passTransientZ = ...
            isfinite(transientZForFilter) & ...
            transientZForFilter >= opts.autoSpikeTransientZMin;
    else
        passTransientZ = true(N,1);
    end

    if opts.autoSpikeRequireGfpDuplicateKeep
        passDuplicate = logical(gfpDuplicateKeep);
    else
        passDuplicate = true(N,1);
    end

    autoSpikeQualityPass = ...
        autoSpike & ...
        passSpikeScore & ...
        passArtifactScore & ...
        passClassicScore & ...
        passTransientZ & ...
        passDuplicate;


    autoSpikeFilterReason = append_filter_reason(autoSpikeFilterReason, autoSpike & ~passSpikeScore, sprintf('spikeScore<%.2f', opts.autoSpikeScoreMin));
    autoSpikeFilterReason = append_filter_reason(autoSpikeFilterReason, autoSpike & ~passArtifactScore, sprintf('artifactScore>%.2f', opts.autoSpikeArtifactMax));
    autoSpikeFilterReason = append_filter_reason(autoSpikeFilterReason, autoSpike & ~passClassicScore, sprintf('classicShape<%.2f', opts.autoSpikeClassicMin));
    if opts.useAutoSpikeTransientZFilter
        autoSpikeFilterReason = append_filter_reason( ...
            autoSpikeFilterReason, ...
            autoSpike & ~passTransientZ, ...
            sprintf('transientZ<%.2f', ...
            opts.autoSpikeTransientZMin));
    end
    autoSpikeFilterReason = append_filter_reason(autoSpikeFilterReason, autoSpike & ~passDuplicate, 'duplicate-merged-out');
end
autoSpikeFilterReason(autoSpike & autoSpikeQualityPass) = "pass";

autoSpikeUse = autoSpike & autoSpikeQualityPass;
autoSpikeRejected = autoSpike & ~autoSpikeQualityPass;

trainLabel(humanSpike | autoSpikeUse) = 1;
trainLabel(humanNoSpike | hardFP | autoNoSpike) = 0;

useForTraining = humanSpike | humanNoSpike | autoSpikeUse | hardFP | autoNoSpike;

trainWeight(humanSpike | humanNoSpike) = 1.0;

pseudoUse = autoSpikeUse | hardFP | autoNoSpike;
pseudoW = feedbackWeight;
pseudoW(~isfinite(pseudoW) | pseudoW <= 0) = 0.5;
trainWeight(pseudoUse) = pseudoW(pseudoUse);

labelSource(autoSpikeRejected & ~humanSpike & ~humanNoSpike) = "auto-spike-filtered-out";
labelSource(humanSpike) = "human-spike";
labelSource(humanNoSpike) = "human-no-spike";
labelSource(autoSpikeUse & ~humanSpike & ~humanNoSpike) = "auto-spike";
labelSource(hardFP & ~humanSpike & ~humanNoSpike) = "hard-FP";
labelSource(autoNoSpike & ~humanSpike & ~humanNoSpike) = "auto-no-spike";
eventSampleCol = get_numeric_col(T, {'refinedSampleLocal','modelCenterSampleLocal','eventSample','sample'}, nan(N,1));
if ~isempty(eventSampleLocal) && numel(eventSampleLocal) == N
    eventSampleCol = double(eventSampleLocal(:));
end

eventTimeCol = get_numeric_col(T, {'eventTimeSec','modelCenterTimeSec','time_sec'}, nan(N,1));
probSpike = get_numeric_col(T, 'probSpike', nan(N,1));

rawFile = get_string_col(T, 'rawFile', repmat(rawFileFromMat, N, 1));
rawFile(rawFile == "") = rawFileFromMat;

sourceStep6File = erase(string(feedbackFile), "_autofeedback.mat");
sourceStep6File = sourceStep6File + ".mat";

Tone = table();
Tone.sourceAutofeedbackFile = repmat(string(feedbackFile), N, 1);
Tone.sourceStep6File = repmat(sourceStep6File, N, 1);
Tone.rawFile = rawFile;
Tone.rowIndex = (1:N)';
Tone.eventSampleLocal = eventSampleCol;
Tone.eventTimeSec = eventTimeCol;
Tone.probSpike = probSpike;
Tone.reviewLabel = reviewLabel;
Tone.pseudoLabel = pseudoLabel;
Tone.feedbackWeight = feedbackWeight;
Tone.trainLabel = trainLabel;
Tone.trainWeight = trainWeight;
Tone.useForTraining = useForTraining;
Tone.labelSource = labelSource;
Tone.autoSpikeCandidate = autoSpike;
Tone.autoSpikeQualityPass = autoSpikeQualityPass;
Tone.autoSpikeFilterReason = autoSpikeFilterReason;
Tone.gfpDuplicateKeep = gfpDuplicateKeep;
Tone.autoSpikeScoreMin = repmat(double(opts.autoSpikeScoreMin), N, 1);
Tone.autoSpikeClassicMin = repmat(double(opts.autoSpikeClassicMin), N, 1);
Tone.autoSpikeArtifactMax = repmat(double(opts.autoSpikeArtifactMax), N, 1);
Tone.autoSpikeRequireGfpDuplicateKeep = repmat(logical(opts.autoSpikeRequireGfpDuplicateKeep), N, 1);
Tone.transientZ = transientZForFilter;
Tone.autoSpikeUseTransientZFilter = repmat(logical(opts.useAutoSpikeTransientZFilter), N, 1);
Tone.autoSpikeTransientZMin = repmat(double(opts.autoSpikeTransientZMin), N, 1);

scoreNames = { ...
    'spikeScore', ...
    'artifactScore', ...
    'reviewAidScore', ...
    'classicTransientScore', ...
    'transientStrengthScore', ...
    'peakToPeakAmpScore', ...
    'sensorSupportScore', ...
    'spatialClusterScore', ...
    'regionalityScore', ...
    'sharpnessScore', ...
    'sharpnessWidthMs', ...
    'artifactPenalty', ...
    'singleChannelPenalty', ...
    'ecgCorrScore', ...
    'eogCorrScore', ...
    'spikeWaveCorr', ...
    'spikeWaveLagMs', ...
    'spikeWaveChan'};

for ii = 1:numel(scoreNames)
    nm = scoreNames{ii};
    Tone.(nm) = get_numeric_col(T, nm, nan(N,1));
end

Tone.bestGfpRegion = get_string_col(T, 'bestGfpRegion', repmat("", N, 1));
Tone.templateSuggestion = get_string_col(T, 'templateSuggestion', repmat("", N, 1));
Tone.reviewFlags = get_string_col(T, 'reviewFlags', repmat("", N, 1));
end

function Ts = summarize_feedback_table(T, fileName)

Ts = table();
Ts.file = string(fileName);
Ts.nEvents = height(T);
Ts.nUseForTraining = sum(T.useForTraining);
Ts.nTrainSpike = sum(T.useForTraining & T.trainLabel == 1);
Ts.nTrainNoSpike = sum(T.useForTraining & T.trainLabel == 0);
wSpike = T.trainWeight(T.useForTraining & T.trainLabel == 1);
wSpike = wSpike(isfinite(wSpike));
Ts.weightSpike = sum(wSpike);
wNoSpike = T.trainWeight(T.useForTraining & T.trainLabel == 0);
wNoSpike = wNoSpike(isfinite(wNoSpike));
Ts.weightNoSpike = sum(wNoSpike);
Ts.nHumanSpike = sum(T.labelSource == "human-spike");
Ts.nHumanNoSpike = sum(T.labelSource == "human-no-spike");
Ts.nAutoSpike = sum(T.labelSource == "auto-spike");
if ismember('autoSpikeCandidate', T.Properties.VariableNames)
    Ts.nAutoSpikeCandidates = sum(T.autoSpikeCandidate);
    Ts.nAutoSpikeQualityPass = sum(T.autoSpikeCandidate & T.autoSpikeQualityPass);
else
    Ts.nAutoSpikeCandidates = Ts.nAutoSpike;
    Ts.nAutoSpikeQualityPass = Ts.nAutoSpike;
end
Ts.nAutoSpikeFilteredOut = sum(T.labelSource == "auto-spike-filtered-out");
Ts.nHardFP = sum(T.labelSource == "hard-FP");
Ts.nAutoNoSpike = sum(T.labelSource == "auto-no-spike");
Ts.nIgnored = sum(~T.useForTraining);
end

function x = get_numeric_col(T, names, defaultValue)

if ischar(names) || isstring(names)
    names = cellstr(names);
end

x = defaultValue;
for ii = 1:numel(names)
    nm = names{ii};
    if ismember(nm, T.Properties.VariableNames)
        try
            x = double(T.(nm));
        catch
            x = defaultValue;
        end
        x = x(:);
        return;
    end
end
end

function s = get_string_col(T, names, defaultValue)

if ischar(names) || isstring(names)
    names = cellstr(names);
end

s = string(defaultValue);
s = s(:);

for ii = 1:numel(names)
    nm = names{ii};
    if ismember(nm, T.Properties.VariableNames)
        try
            s = string(T.(nm));
            s = s(:);
        catch
            s = string(defaultValue);
            s = s(:);
        end
        return;
    end
end
end

function tf = get_logical_col(T, names, defaultValue)

if ischar(names) || isstring(names)
    names = cellstr(names);
end

tf = logical(defaultValue);
tf = tf(:);
for ii = 1:numel(names)
    nm = names{ii};
    if ismember(nm, T.Properties.VariableNames)
        try
            v = T.(nm);
            if islogical(v)
                tf = v(:);
            elseif isnumeric(v)
                tf = logical(double(v(:)));
            else
                s = lower(strtrim(string(v)));
                tf = s == "true" | s == "1" | s == "yes" | s == "keep";
                tf = tf(:);
            end
        catch
            tf = logical(defaultValue);
            tf = tf(:);
        end
        return;
    end
end
end

function reason = append_filter_reason(reason, mask, tag)
reason = string(reason);
reason = reason(:);
mask = logical(mask(:));
tag = string(tag);
for ii = find(mask)'
    if reason(ii) == ""
        reason(ii) = tag;
    else
        reason(ii) = reason(ii) + ";" + tag;
    end
end
end

function txt = on_off_text(tf)
if tf
    txt = 'ON';
else
    txt = 'OFF';
end
end
