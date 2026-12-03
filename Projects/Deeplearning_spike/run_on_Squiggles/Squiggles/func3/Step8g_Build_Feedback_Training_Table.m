function Step8g_Build_Feedback_Training_Table( ...
        feedbackPattern, feedbackDir, outPrefix, balanceOpts)
% Build training-feedback tables from Step7b *_autofeedback.mat files.
%
% Optional automatic-spike filters:
%   spike score, classic transient score, artifact score, duplicate status,
%   transient Z, and template correlation/suggestion.

clc

if nargin < 1 || isempty(feedbackPattern)
    feedbackPattern = '*_autofeedback.mat';
end
if nargin < 2 || isempty(feedbackDir)
    feedbackDir = pwd;
end
if nargin < 3 || isempty(outPrefix)
    outPrefix = fullfile(feedbackDir, ...
        'Step8_feedback_training_table');
elseif ~contains(outPrefix, filesep)
    outPrefix = fullfile(feedbackDir, outPrefix);
end
if nargin < 4 || isempty(balanceOpts)
    balanceOpts = struct();
end

balanceOpts = default_balance_opts(balanceOpts);

L = dir(fullfile(feedbackDir, feedbackPattern));
if isempty(L)
    error('No autofeedback MAT files found:\n%s', ...
        fullfile(feedbackDir, feedbackPattern));
end
feedbackFiles = fullfile({L.folder}, {L.name})';

fprintf('\nFound %d autofeedback files.\n', numel(feedbackFiles));
fprintf(['Auto-spike filters: %s | spikeScore>=%.2f' ...
    ' | classicShape>=%.2f | artifactScore<=%.2f' ...
    ' | require gfpDuplicateKeep=%d\n'], ...
    on_off_text(balanceOpts.useStrictAutoSpikeFilters), ...
    balanceOpts.autoSpikeScoreMin, ...
    balanceOpts.autoSpikeClassicMin, ...
    balanceOpts.autoSpikeArtifactMax, ...
    balanceOpts.autoSpikeRequireGfpDuplicateKeep);

fprintf('Transient-Z filter: %s', ...
    on_off_text(balanceOpts.useAutoSpikeTransientZFilter));
if balanceOpts.useAutoSpikeTransientZFilter
    fprintf(' | transientZ>=%.2f\n', ...
        balanceOpts.autoSpikeTransientZMin);
else
    fprintf(' | retained for analysis only\n');
end

fprintf('Template filter: %s', ...
    on_off_text(balanceOpts.useAutoSpikeTemplateFilter));
if balanceOpts.useAutoSpikeTemplateFilter
    fprintf(' | templateCorr>=%.2f | require spike-like=%d\n', ...
        balanceOpts.autoSpikeTemplateCorrMin, ...
        balanceOpts.autoSpikeTemplateRequireSpikeLike);
else
    fprintf(' | retained for analysis only\n');
end

TfeedbackAll = [];
TfileSummary = [];

for ff = 1:numel(feedbackFiles)
    fprintf('[%03d/%03d] %s\n', ...
        ff, numel(feedbackFiles), feedbackFiles{ff});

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

    Tone = make_feedback_rows( ...
        T, feedbackFiles{ff}, eventSampleLocal, rawFile, balanceOpts);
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
[Tbalanced, balanceSummary] = ...
    make_balanced_training_table(Ttrain, balanceOpts);
overallSummary = summarize_feedback_table( ...
    TfeedbackAll, "ALL_FILES");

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
    writetable([TfileSummary; overallSummary], ...
        [outPrefix '_file_summary.xlsx']);
catch ME
    warning(['Could not write XLSX outputs. CSV/MAT outputs were ' ...
        'still saved.\n%s'], ME.message);
end

save(outMat, ...
    'TfeedbackAll', 'Ttrain', 'Tbalanced', 'TfileSummary', ...
    'overallSummary', 'balanceSummary', 'balanceOpts', ...
    'feedbackFiles', 'feedbackPattern', 'feedbackDir', '-v7.3');

fprintf('\nSaved all-row audit table:\n%s\n', outAllCsv);
fprintf('Saved train-only table:\n%s\n', outTrainCsv);
fprintf('Saved balanced train table:\n%s\n', outBalancedCsv);
fprintf('Saved file summary:\n%s\n', outSummaryCsv);
fprintf('Saved MAT:\n%s\n', outMat);

fprintf('\nTraining rows: %d / %d\n', ...
    height(Ttrain), height(TfeedbackAll));
fprintf('Auto-spike candidates: %d | accepted: %d | filtered: %d\n', ...
    sum(TfeedbackAll.autoSpikeCandidate), ...
    sum(TfeedbackAll.autoSpikeCandidate & ...
        TfeedbackAll.autoSpikeQualityPass), ...
    sum(TfeedbackAll.labelSource == "auto-spike-filtered-out"));
fprintf('Training spikes: %d | no-spikes: %d\n', ...
    sum(Ttrain.trainLabel == 1), sum(Ttrain.trainLabel == 0));
fprintf('Weighted spikes: %.1f | weighted no-spikes: %.1f\n', ...
    sum(Ttrain.trainWeight(Ttrain.trainLabel == 1)), ...
    sum(Ttrain.trainWeight(Ttrain.trainLabel == 0)));

fprintf('\nBalanced training rows: %d / %d\n', ...
    height(Tbalanced), height(Ttrain));
fprintf('Balanced spikes: %d | no-spikes: %d\n', ...
    sum(Tbalanced.trainLabel == 1), ...
    sum(Tbalanced.trainLabel == 0));
fprintf('Balanced weighted spikes: %.1f | no-spikes: %.1f\n', ...
    sum(Tbalanced.trainWeight(Tbalanced.trainLabel == 1)), ...
    sum(Tbalanced.trainWeight(Tbalanced.trainLabel == 0)));
fprintf('Balanced target weighted spike:no-spike = %.2f:1\n', ...
    balanceOpts.targetWeightedSpikeToNoSpike);
end

function opts = default_balance_opts(opts)
opts = set_default(opts, 'targetWeightedSpikeToNoSpike', 2.0);
opts = set_default(opts, 'randomSeed', 13);
opts = set_default(opts, 'keepAllHuman', true);
opts = set_default(opts, 'keepAllNegatives', true);
opts = set_default(opts, 'downsampleAutoSpike', true);
opts = set_default(opts, 'useStrictAutoSpikeFilters', true);
opts = set_default(opts, 'autoSpikeScoreMin', 0.70);
opts = set_default(opts, 'autoSpikeClassicMin', 0.60);
opts = set_default(opts, 'autoSpikeArtifactMax', 0.30);
opts = set_default(opts, ...
    'autoSpikeRequireGfpDuplicateKeep', true);

opts = set_default(opts, ...
    'useAutoSpikeTransientZFilter', false);
opts = set_default(opts, 'autoSpikeTransientZMin', NaN);

opts = set_default(opts, ...
    'useAutoSpikeTemplateFilter', false);
opts = set_default(opts, 'autoSpikeTemplateCorrMin', 0.60);
opts = set_default(opts, ...
    'autoSpikeTemplateRequireSpikeLike', true);
end

function opts = set_default(opts, name, value)
if ~isfield(opts, name) || isempty(opts.(name))
    opts.(name) = value;
end
end

function [Tbalanced, balanceSummary] = ...
        make_balanced_training_table(Ttrain, balanceOpts)

if isempty(Ttrain) || height(Ttrain) == 0
    Tbalanced = Ttrain;
    balanceSummary = summarize_feedback_table( ...
        Tbalanced, "BALANCED_TRAIN");
    balanceSummary.targetWeightedSpikeToNoSpike = ...
        balanceOpts.targetWeightedSpikeToNoSpike;
    balanceSummary.randomSeed = balanceOpts.randomSeed;
    return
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
    targetSpikeWeight = ...
        balanceOpts.targetWeightedSpikeToNoSpike * noSpikeWeight;
    protectedSpikeWeight = ...
        sum(rawWeight(keepIdx & trainLabel == 1));
    remainingSpikeWeight = ...
        targetSpikeWeight - protectedSpikeWeight;

    poolIdx = find(autoSpikeIdx & ~keepIdx);
    if remainingSpikeWeight > 0 && ~isempty(poolIdx)
        rng(balanceOpts.randomSeed);
        poolIdx = poolIdx(randperm(numel(poolIdx)));
        poolW = rawWeight(poolIdx);
        poolW(~isfinite(poolW) | poolW <= 0) = 0.5;
        cumulativeWeight = cumsum(poolW);

        nTake = find(cumulativeWeight <= ...
            remainingSpikeWeight, 1, 'last');
        if isempty(nTake)
            nTake = 0;
        end

        if nTake < numel(poolIdx)
            currentWeight = 0;
            if nTake > 0
                currentWeight = cumulativeWeight(nTake);
            end
            nextWeight = cumulativeWeight(nTake + 1);
            if abs(nextWeight - remainingSpikeWeight) < ...
                    abs(currentWeight - remainingSpikeWeight)
                nTake = nTake + 1;
            end
        end

        if nTake > 0
            keepIdx(poolIdx(1:nTake)) = true;
        end
    end
end

Tbalanced = Ttrain(keepIdx, :);
balanceSummary = summarize_feedback_table( ...
    Tbalanced, "BALANCED_TRAIN");
balanceSummary.targetWeightedSpikeToNoSpike = ...
    balanceOpts.targetWeightedSpikeToNoSpike;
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
    error('Feedback variable is not a table in MAT file:\n%s', ...
        matFile);
end
end

function Tone = make_feedback_rows( ...
        T, feedbackFile, eventSampleLocal, rawFileFromMat, opts)

if nargin < 5 || isempty(opts)
    opts = default_balance_opts(struct());
end
N = height(T);

reviewLabel = get_numeric_col(T, ...
    'reviewLabel', nan(N,1));
pseudoLabel = get_string_col(T, ...
    'pseudoLabel', repmat("review", N,1));
pseudoLabelNorm = lower(strtrim(pseudoLabel));
feedbackWeight = get_numeric_col(T, ...
    'feedbackWeight', zeros(N,1));

spikeScoreForFilter = get_numeric_col(T, ...
    {'spikeScore','Spk'}, nan(N,1));
artifactScoreForFilter = get_numeric_col(T, ...
    {'artifactScore','Art'}, nan(N,1));
classicScoreForFilter = get_numeric_col(T, ...
    {'classicTransientScore','classicShapeScore', ...
     'classicScore','Classic'}, nan(N,1));
gfpDuplicateKeep = get_logical_col(T, ...
    {'gfpDuplicateKeep','duplicateKeep'}, true(N,1));

transientZForFilter = get_numeric_col(T, ...
    {'transientZ','transientZScore', ...
     'classicTransientZ','transient_z'}, nan(N,1));

templateCorrForFilter = get_numeric_col(T, ...
    {'spikeWaveCorr','templateCorr', ...
     'templateCorrelation'}, nan(N,1));
templateSuggestionForFilter = lower(strtrim( ...
    get_string_col(T, ...
    {'templateSuggestion','templateClass','templateLabel'}, ...
    repmat("", N,1))));

trainLabel = nan(N,1);
trainWeight = zeros(N,1);
useForTraining = false(N,1);
labelSource = repmat("ignore", N,1);

humanSpike = isfinite(reviewLabel) & reviewLabel == 1;
humanNoSpike = isfinite(reviewLabel) & reviewLabel == 0;
autoSpike = pseudoLabelNorm == "auto-spike";
hardFP = pseudoLabelNorm == "hard-fp";
autoNoSpike = pseudoLabelNorm == "auto-no-spike";

autoSpikeQualityPass = autoSpike;
autoSpikeFilterReason = repmat("", N,1);

if opts.useStrictAutoSpikeFilters
    passSpikeScore = isfinite(spikeScoreForFilter) & ...
        spikeScoreForFilter >= opts.autoSpikeScoreMin;
    passArtifactScore = isfinite(artifactScoreForFilter) & ...
        artifactScoreForFilter <= opts.autoSpikeArtifactMax;
    passClassicScore = isfinite(classicScoreForFilter) & ...
        classicScoreForFilter >= opts.autoSpikeClassicMin;

    if opts.useAutoSpikeTransientZFilter
        assert(isfinite(opts.autoSpikeTransientZMin), ...
            ['autoSpikeTransientZMin must be finite when ' ...
             'the transient-Z filter is enabled.']);
        passTransientZ = isfinite(transientZForFilter) & ...
            transientZForFilter >= opts.autoSpikeTransientZMin;
    else
        passTransientZ = true(N,1);
    end

    if opts.useAutoSpikeTemplateFilter
        assert(isfinite(opts.autoSpikeTemplateCorrMin), ...
            ['autoSpikeTemplateCorrMin must be finite when ' ...
             'the template filter is enabled.']);
        passTemplateCorr = isfinite(templateCorrForFilter) & ...
            templateCorrForFilter >= opts.autoSpikeTemplateCorrMin;

        if opts.autoSpikeTemplateRequireSpikeLike
            passTemplateSuggestion = ...
                templateSuggestionForFilter == "spike-like";
        else
            passTemplateSuggestion = true(N,1);
        end
        passTemplate = ...
            passTemplateCorr & passTemplateSuggestion;
    else
        passTemplateCorr = true(N,1);
        passTemplateSuggestion = true(N,1);
        passTemplate = true(N,1);
    end

    if opts.autoSpikeRequireGfpDuplicateKeep
        passDuplicate = logical(gfpDuplicateKeep);
    else
        passDuplicate = true(N,1);
    end

    autoSpikeQualityPass = autoSpike & ...
        passSpikeScore & passArtifactScore & ...
        passClassicScore & passTransientZ & ...
        passTemplate & passDuplicate;

    autoSpikeFilterReason = append_filter_reason( ...
        autoSpikeFilterReason, autoSpike & ~passSpikeScore, ...
        sprintf('spikeScore<%.2f', opts.autoSpikeScoreMin));
    autoSpikeFilterReason = append_filter_reason( ...
        autoSpikeFilterReason, autoSpike & ~passArtifactScore, ...
        sprintf('artifactScore>%.2f', ...
        opts.autoSpikeArtifactMax));
    autoSpikeFilterReason = append_filter_reason( ...
        autoSpikeFilterReason, autoSpike & ~passClassicScore, ...
        sprintf('classicShape<%.2f', ...
        opts.autoSpikeClassicMin));

    if opts.useAutoSpikeTransientZFilter
        autoSpikeFilterReason = append_filter_reason( ...
            autoSpikeFilterReason, autoSpike & ~passTransientZ, ...
            sprintf('transientZ<%.2f', ...
            opts.autoSpikeTransientZMin));
    end

    if opts.useAutoSpikeTemplateFilter
        autoSpikeFilterReason = append_filter_reason( ...
            autoSpikeFilterReason, ...
            autoSpike & ~passTemplateCorr, ...
            sprintf('templateCorr<%.2f', ...
            opts.autoSpikeTemplateCorrMin));

        if opts.autoSpikeTemplateRequireSpikeLike
            autoSpikeFilterReason = append_filter_reason( ...
                autoSpikeFilterReason, ...
                autoSpike & ~passTemplateSuggestion, ...
                'template-not-spike-like');
        end
    end

    autoSpikeFilterReason = append_filter_reason( ...
        autoSpikeFilterReason, autoSpike & ~passDuplicate, ...
        'duplicate-merged-out');
end

autoSpikeFilterReason( ...
    autoSpike & autoSpikeQualityPass) = "pass";

autoSpikeUse = autoSpike & autoSpikeQualityPass;
autoSpikeRejected = autoSpike & ~autoSpikeQualityPass;

trainLabel(humanSpike | autoSpikeUse) = 1;
trainLabel(humanNoSpike | hardFP | autoNoSpike) = 0;
useForTraining = humanSpike | humanNoSpike | ...
    autoSpikeUse | hardFP | autoNoSpike;

trainWeight(humanSpike | humanNoSpike) = 1.0;
pseudoUse = autoSpikeUse | hardFP | autoNoSpike;
pseudoWeight = feedbackWeight;
pseudoWeight(~isfinite(pseudoWeight) | ...
    pseudoWeight <= 0) = 0.5;
trainWeight(pseudoUse) = pseudoWeight(pseudoUse);

labelSource(autoSpikeRejected & ...
    ~humanSpike & ~humanNoSpike) = "auto-spike-filtered-out";
labelSource(humanSpike) = "human-spike";
labelSource(humanNoSpike) = "human-no-spike";
labelSource(autoSpikeUse & ...
    ~humanSpike & ~humanNoSpike) = "auto-spike";
labelSource(hardFP & ...
    ~humanSpike & ~humanNoSpike) = "hard-FP";
labelSource(autoNoSpike & ...
    ~humanSpike & ~humanNoSpike) = "auto-no-spike";

eventSampleCol = get_numeric_col(T, ...
    {'refinedSampleLocal','modelCenterSampleLocal', ...
     'eventSample','sample'}, nan(N,1));
if ~isempty(eventSampleLocal) && numel(eventSampleLocal) == N
    eventSampleCol = double(eventSampleLocal(:));
end
eventTimeCol = get_numeric_col(T, ...
    {'eventTimeSec','modelCenterTimeSec','time_sec'}, nan(N,1));
probSpike = get_numeric_col(T, 'probSpike', nan(N,1));
rawFile = get_string_col(T, ...
    'rawFile', repmat(rawFileFromMat, N,1));
rawFile(rawFile == "") = rawFileFromMat;
sourceStep6File = erase( ...
    string(feedbackFile), "_autofeedback.mat") + ".mat";

Tone = table();
Tone.sourceAutofeedbackFile = ...
    repmat(string(feedbackFile), N,1);
Tone.sourceStep6File = repmat(sourceStep6File, N,1);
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

Tone.autoSpikeScoreMin = repmat( ...
    double(opts.autoSpikeScoreMin), N,1);
Tone.autoSpikeClassicMin = repmat( ...
    double(opts.autoSpikeClassicMin), N,1);
Tone.autoSpikeArtifactMax = repmat( ...
    double(opts.autoSpikeArtifactMax), N,1);
Tone.autoSpikeRequireGfpDuplicateKeep = repmat( ...
    logical(opts.autoSpikeRequireGfpDuplicateKeep), N,1);

Tone.transientZ = transientZForFilter;
Tone.autoSpikeUseTransientZFilter = repmat( ...
    logical(opts.useAutoSpikeTransientZFilter), N,1);
Tone.autoSpikeTransientZMin = repmat( ...
    double(opts.autoSpikeTransientZMin), N,1);

Tone.templateCorr = templateCorrForFilter;
Tone.templateSuggestion = templateSuggestionForFilter;
Tone.autoSpikeUseTemplateFilter = repmat( ...
    logical(opts.useAutoSpikeTemplateFilter), N,1);
Tone.autoSpikeTemplateCorrMin = repmat( ...
    double(opts.autoSpikeTemplateCorrMin), N,1);
Tone.autoSpikeTemplateRequireSpikeLike = repmat( ...
    logical(opts.autoSpikeTemplateRequireSpikeLike), N,1);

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
    name = scoreNames{ii};
    Tone.(name) = get_numeric_col(T, name, nan(N,1));
end

Tone.bestGfpRegion = get_string_col(T, ...
    'bestGfpRegion', repmat("", N,1));
Tone.reviewFlags = get_string_col(T, ...
    'reviewFlags', repmat("", N,1));
end

function summaryTable = summarize_feedback_table(T, fileName)
summaryTable = table();
summaryTable.file = string(fileName);
summaryTable.nEvents = height(T);
summaryTable.nUseForTraining = sum(T.useForTraining);
summaryTable.nTrainSpike = ...
    sum(T.useForTraining & T.trainLabel == 1);
summaryTable.nTrainNoSpike = ...
    sum(T.useForTraining & T.trainLabel == 0);

spikeWeight = T.trainWeight( ...
    T.useForTraining & T.trainLabel == 1);
spikeWeight = spikeWeight(isfinite(spikeWeight));
summaryTable.weightSpike = sum(spikeWeight);

noSpikeWeight = T.trainWeight( ...
    T.useForTraining & T.trainLabel == 0);
noSpikeWeight = noSpikeWeight(isfinite(noSpikeWeight));
summaryTable.weightNoSpike = sum(noSpikeWeight);

summaryTable.nHumanSpike = ...
    sum(T.labelSource == "human-spike");
summaryTable.nHumanNoSpike = ...
    sum(T.labelSource == "human-no-spike");
summaryTable.nAutoSpike = ...
    sum(T.labelSource == "auto-spike");
summaryTable.nAutoSpikeCandidates = ...
    sum(T.autoSpikeCandidate);
summaryTable.nAutoSpikeQualityPass = ...
    sum(T.autoSpikeCandidate & T.autoSpikeQualityPass);
summaryTable.nAutoSpikeFilteredOut = ...
    sum(T.labelSource == "auto-spike-filtered-out");
summaryTable.nHardFP = sum(T.labelSource == "hard-FP");
summaryTable.nAutoNoSpike = ...
    sum(T.labelSource == "auto-no-spike");
summaryTable.nIgnored = sum(~T.useForTraining);
end

function values = get_numeric_col(T, names, defaultValue)
if ischar(names) || isstring(names)
    names = cellstr(names);
end
values = defaultValue;
for ii = 1:numel(names)
    name = names{ii};
    if ismember(name, T.Properties.VariableNames)
        try
            values = double(T.(name));
        catch
            values = defaultValue;
        end
        values = values(:);
        return
    end
end
end

function values = get_string_col(T, names, defaultValue)
if ischar(names) || isstring(names)
    names = cellstr(names);
end
values = string(defaultValue);
values = values(:);
for ii = 1:numel(names)
    name = names{ii};
    if ismember(name, T.Properties.VariableNames)
        try
            values = string(T.(name));
            values = values(:);
        catch
            values = string(defaultValue);
            values = values(:);
        end
        return
    end
end
end

function values = get_logical_col(T, names, defaultValue)
if ischar(names) || isstring(names)
    names = cellstr(names);
end
values = logical(defaultValue);
values = values(:);
for ii = 1:numel(names)
    name = names{ii};
    if ismember(name, T.Properties.VariableNames)
        try
            raw = T.(name);
            if islogical(raw)
                values = raw(:);
            elseif isnumeric(raw)
                values = logical(double(raw(:)));
            else
                text = lower(strtrim(string(raw)));
                values = text == "true" | text == "1" | ...
                    text == "yes" | text == "keep";
                values = values(:);
            end
        catch
            values = logical(defaultValue);
            values = values(:);
        end
        return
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

function text = on_off_text(value)
if value
    text = 'ON';
else
    text = 'OFF';
end
end
