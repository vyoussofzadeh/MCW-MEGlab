function outputs = Step8g_Build_Round03_Human_AutoFB_Background(feedbackDir, feedbackPattern, modelFile, datasetFileOverride, opts)
%% ------------------------------------------------------------------------
% Step8g_Build_Round03_Human_AutoFB_Background.m
%
% Build round03 feedback from human labels, clean AutoFB labels, and optional random background.
%
% Default policy for round03:
%   human-spike                    -> spike,    weight 1.00
%   clean/conservative auto-spike  -> spike,    weight 0.10
%   human-no-spike                 -> no-spike, weight 1.00
%   hard-FP                         -> no-spike, weight 0.25
%   auto-no-spike                   -> no-spike, weight 0.10
%   review/uncertain/unreviewed     -> ignored
%
% Outputs in feedbackDir:
%   feedback_round03_human_autofb_clean_all.csv
%   feedback_round03_human_autofb_clean_train.csv
%   feedback_round03_human_autofb_clean_file_summary.csv
%   feedback_round03_human_autofb_clean_table.mat
%   feedback_round03_human_autofb_clean_epochs.mat  (if Step9 is on path)
% -------------------------------------------------------------------------

clc;

if nargin < 1 || isempty(feedbackDir)
    feedbackDir = '/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500';
end
if nargin < 2 || isempty(feedbackPattern)
    feedbackPattern = '*_autofeedback.mat';
end
if nargin < 3 || isempty(modelFile)
    modelFile = '/data/MEG/Research/SpikeDetection/DL_model/Step5_lowmem_CNN1D_bp5_50_m250_p500_20260604_134703.mat';
end
if nargin < 4
    datasetFileOverride = '/data/MEG/Research/SpikeDetection/DL_model/dataset_DL_ready_win_m250_p500_bp5_50.mat';
end
if nargin < 5 || isempty(opts)
    opts = struct();
end
opts = default_round03_opts(opts);

outPrefix = fullfile(feedbackDir, 'feedback_round03_human_autofb_clean');
outputs = struct();
outputs.allCsv = [outPrefix '_all.csv'];
outputs.trainCsv = [outPrefix '_train.csv'];
outputs.summaryCsv = [outPrefix '_file_summary.csv'];
outputs.tableMat = [outPrefix '_table.mat'];
outputs.epochMat = [outPrefix '_epochs.mat'];
outputs.epochPlusBackgroundMat = [outPrefix '_plus_background_epochs.mat'];
outputs.modelFile = modelFile;
outputs.datasetFileOverride = datasetFileOverride;

L = dir(fullfile(feedbackDir, feedbackPattern));
if isempty(L)
    error('No feedback files found:\n%s', fullfile(feedbackDir, feedbackPattern));
end
feedbackFiles = fullfile({L.folder}, {L.name})';

fprintf('\nRound03 human + clean AutoFB + background feedback build\n');
fprintf('Feedback dir: %s\n', feedbackDir);
fprintf('Pattern:      %s\n', feedbackPattern);
fprintf('Files:        %d\n', numel(feedbackFiles));
fprintf('Model:        %s\n', modelFile);
if ~isempty(datasetFileOverride)
    fprintf('Dataset:      %s\n', datasetFileOverride);
end
fprintf('Weights: auto-spike %.2f | hard-FP %.2f | auto-no-spike %.2f\n', ...
    opts.autoSpikeWeight, opts.hardFpWeight, opts.autoNoSpikeWeight);
fprintf('Exclude auto-spike review-priority/outliers: %d\n', opts.excludeAutoSpikeOutliers);
fprintf('Include human reviewed labels: %d\n', opts.includeHumanReviewed);
fprintf('Conservative auto-spike: Tpl >= %.2f | Aid >= %.2f | Sharp >= %.2f | TplSug=spike-like | Out=0\n', ...
    opts.minTemplateCorr, opts.minReviewAid, opts.minSharpness);
fprintf('Conservative hard-FP: artifact >= %.2f OR spikeScore <= %.2f OR artifactPenalty >= %.2f\n\n', ...
    opts.minHardFpArtifactScore, opts.maxHardFpSpikeScore, opts.minHardFpArtifactPenalty);

Tall = table();
Tsummary = table();

for ff = 1:numel(feedbackFiles)
    f = feedbackFiles{ff};
    fprintf('[%03d/%03d] %s\n', ff, numel(feedbackFiles), f);

    S = load(f);
    T = get_feedback_table_from_mat(S, f);
    eventSampleLocal = get_event_sample_local_from_mat_or_table(S, T);
    rawFileFromMat = get_raw_file_from_mat(S);

    Tone = make_weak_autofb_rows(T, f, eventSampleLocal, rawFileFromMat, opts);
    ToneSummary = summarize_weak_table(Tone, f);

    Tall = [Tall; Tone]; %#ok<AGROW>
    Tsummary = [Tsummary; ToneSummary]; %#ok<AGROW>
end

Ttrain = Tall(Tall.useForTraining,:);
TallSummary = summarize_weak_table(Tall, "ALL_FILES");
TsummaryOut = [Tsummary; TallSummary];

writetable(Tall, outputs.allCsv);
writetable(Ttrain, outputs.trainCsv);
writetable(TsummaryOut, outputs.summaryCsv);
try
    writetable(Tall, [outPrefix '_all.xlsx']);
    writetable(Ttrain, [outPrefix '_train.xlsx']);
    writetable(TsummaryOut, [outPrefix '_file_summary.xlsx']);
catch ME
    warning('Could not write XLSX outputs. CSV/MAT outputs were still saved.\n%s', ME.message);
end

save(outputs.tableMat, 'Tall', 'Ttrain', 'TsummaryOut', 'opts', 'outputs', ...
    'feedbackFiles', 'feedbackDir', 'feedbackPattern', 'modelFile', 'datasetFileOverride', '-v7.3');

fprintf('\nSaved round03 all rows:\n%s\n', outputs.allCsv);
fprintf('Saved round03 train rows:\n%s\n', outputs.trainCsv);
fprintf('Saved round03 summary:\n%s\n', outputs.summaryCsv);
fprintf('Saved round03 table MAT:\n%s\n', outputs.tableMat);

fprintf('\nTraining rows: %d / %d\n', height(Ttrain), height(Tall));
fprintf('Training spikes: %d | no-spikes: %d\n', sum(Ttrain.trainLabel == 1), sum(Ttrain.trainLabel == 0));
fprintf('Weighted spikes: %.1f | weighted no-spikes: %.1f\n', ...
    nansum_local(Ttrain.trainWeight(Ttrain.trainLabel == 1)), nansum_local(Ttrain.trainWeight(Ttrain.trainLabel == 0)));
fprintf('Ignored auto-spike review-priority/outliers: %d\n', sum(Tall.isAutoSpikeOutlier & ~Tall.useForTraining));

if opts.createEpochs
    if exist('Step9_Create_Balanced_Feedback_Epochs_From_Table', 'file') ~= 2
        warning('Step9_Create_Balanced_Feedback_Epochs_From_Table is not on path. Skipping epoch extraction.');
    else
        fprintf('\nCreating round03 epochs with Step9...\n');
        feedback = Step9_Create_Balanced_Feedback_Epochs_From_Table( ...
            outputs.trainCsv, feedbackDir, modelFile, datasetFileOverride, outputs.epochMat); %#ok<NASGU>
        fprintf('Saved round03 epochs:\n%s\n', outputs.epochMat);

        if opts.addBackground
            if exist('Step8d_Add_Random_Background_NoSpike_Epochs', 'file') ~= 2
                warning('Step8d_Add_Random_Background_NoSpike_Epochs is not on path. Skipping background addition.');
            else
                bgOut = outputs.epochPlusBackgroundMat;
                if ~isempty(opts.backgroundOutFile)
                    bgOut = opts.backgroundOutFile;
                end
                fprintf('\nAdding random background no-spike epochs with Step8d...\n');
                feedbackBg = Step8d_Add_Random_Background_NoSpike_Epochs(outputs.epochMat, bgOut, opts.backgroundOpts); %#ok<NASGU>
                outputs.epochPlusBackgroundMat = bgOut;
                fprintf('Saved round03 + background epochs:\n%s\n', outputs.epochPlusBackgroundMat);
            end
        end
    end
end
end

function opts = default_round03_opts(opts)
if ~isfield(opts, 'autoSpikeWeight') || isempty(opts.autoSpikeWeight)
    opts.autoSpikeWeight = 0.10;
end
if ~isfield(opts, 'hardFpWeight') || isempty(opts.hardFpWeight)
    opts.hardFpWeight = 0.25;
end
if ~isfield(opts, 'autoNoSpikeWeight') || isempty(opts.autoNoSpikeWeight)
    opts.autoNoSpikeWeight = 0.10;
end
if ~isfield(opts, 'excludeAutoSpikeOutliers') || isempty(opts.excludeAutoSpikeOutliers)
    opts.excludeAutoSpikeOutliers = true;
end
if ~isfield(opts, 'includeHumanReviewed') || isempty(opts.includeHumanReviewed)
    opts.includeHumanReviewed = true;
end
if ~isfield(opts, 'minTemplateCorr') || isempty(opts.minTemplateCorr)
    opts.minTemplateCorr = 0.70;
end
if ~isfield(opts, 'minReviewAid') || isempty(opts.minReviewAid)
    opts.minReviewAid = 0.80;
end
if ~isfield(opts, 'minSharpness') || isempty(opts.minSharpness)
    opts.minSharpness = 0.60;
end
if ~isfield(opts, 'minHardFpArtifactScore') || isempty(opts.minHardFpArtifactScore)
    opts.minHardFpArtifactScore = 0.60;
end
if ~isfield(opts, 'maxHardFpSpikeScore') || isempty(opts.maxHardFpSpikeScore)
    opts.maxHardFpSpikeScore = 0.35;
end
if ~isfield(opts, 'minHardFpArtifactPenalty') || isempty(opts.minHardFpArtifactPenalty)
    opts.minHardFpArtifactPenalty = 0.60;
end
if ~isfield(opts, 'addBackground') || isempty(opts.addBackground)
    opts.addBackground = true;
end
if ~isfield(opts, 'backgroundOutFile') || isempty(opts.backgroundOutFile)
    opts.backgroundOutFile = '';
end
if ~isfield(opts, 'backgroundOpts') || isempty(opts.backgroundOpts)
    opts.backgroundOpts = struct();
end
if ~isfield(opts, 'createEpochs') || isempty(opts.createEpochs)
    opts.createEpochs = true;
end
end

function T = get_feedback_table_from_mat(S, matFile)
if isfield(S, 'Tfeedback') && istable(S.Tfeedback)
    T = S.Tfeedback;
elseif isfield(S, 'TfullFeedback') && istable(S.TfullFeedback)
    T = S.TfullFeedback;
elseif isfield(S, 'Treviewed') && istable(S.Treviewed)
    T = S.Treviewed;
elseif isfield(S, 'Tfull') && istable(S.Tfull)
    T = S.Tfull;
else
    error('No feedback table found in MAT file:\n%s', matFile);
end
end

function rawFile = get_raw_file_from_mat(S)
rawFile = "";
if isfield(S, 'rawFile') && ~isempty(S.rawFile)
    rawFile = string(S.rawFile);
elseif isfield(S, 'opts') && isstruct(S.opts) && isfield(S.opts, 'rawFile') && ~isempty(S.opts.rawFile)
    rawFile = string(S.opts.rawFile);
end
end

function eventSampleLocal = get_event_sample_local_from_mat_or_table(S, T)
N = height(T);
eventSampleLocal = nan(N,1);
if isfield(S, 'eventSampleLocal') && numel(S.eventSampleLocal) == N
    eventSampleLocal = double(S.eventSampleLocal(:));
    return;
end
names = {'refinedSampleLocal','modelCenterSampleLocal','eventSampleLocal','centerSampleLocal'};
for ii = 1:numel(names)
    nm = names{ii};
    if ismember(nm, T.Properties.VariableNames)
        eventSampleLocal = double(T.(nm));
        eventSampleLocal = eventSampleLocal(:);
        return;
    end
end
end

function Tone = make_weak_autofb_rows(T, feedbackFile, eventSampleLocal, rawFileFromMat, opts)
N = height(T);

reviewLabel = get_numeric_col(T, 'reviewLabel', nan(N,1));
pseudoLabel = get_string_col(T, 'pseudoLabel', repmat("review", N, 1));
feedbackWeight = get_numeric_col(T, 'feedbackWeight', zeros(N,1));
probSpike = get_numeric_col(T, 'probSpike', nan(N,1));
eventTimeCol = get_numeric_col(T, {'eventTimeSec','modelCenterTimeSec','time_sec'}, nan(N,1));
rawFile = get_string_col(T, 'rawFile', repmat(rawFileFromMat, N, 1));
rawFile(rawFile == "") = rawFileFromMat;

if isempty(eventSampleLocal) || numel(eventSampleLocal) ~= N
    eventSampleLocal = get_numeric_col(T, {'refinedSampleLocal','modelCenterSampleLocal','eventSampleLocal','centerSampleLocal','eventSample','sample'}, nan(N,1));
end

[outlierScore, isOutlier] = compute_auto_spike_outlier_score(T, pseudoLabel);

trainLabel = nan(N,1);
trainWeight = zeros(N,1);
useForTraining = false(N,1);
labelSource = repmat("ignore", N, 1);

humanSpike = isfinite(reviewLabel) & reviewLabel == 1;
humanNoSpike = isfinite(reviewLabel) & reviewLabel == 0;
autoSpike = strcmpi(cellstr(pseudoLabel), 'auto-spike');
hardFP = strcmpi(cellstr(pseudoLabel), 'hard-FP');
autoNoSpike = strcmpi(cellstr(pseudoLabel), 'auto-no-spike');

tplCorr = get_numeric_col(T, {'spikeWaveCorr','templateCorr','templateScore'}, nan(N,1));
reviewAid = get_numeric_col(T, {'reviewAidScore','aidScore'}, nan(N,1));
sharpness = get_numeric_col(T, 'sharpnessScore', nan(N,1));
spikeScore = get_numeric_col(T, 'spikeScore', nan(N,1));
artifactScore = get_numeric_col(T, 'artifactScore', nan(N,1));
artifactPenalty = get_numeric_col(T, 'artifactPenalty', nan(N,1));
tplSug = get_string_col(T, {'templateSuggestion','TplSug'}, repmat("", N, 1));

cleanAutoSpike = autoSpike & strcmpi(cellstr(tplSug), 'spike-like') & ...
    isfinite(tplCorr) & tplCorr >= opts.minTemplateCorr & ...
    isfinite(reviewAid) & reviewAid >= opts.minReviewAid & ...
    isfinite(sharpness) & sharpness >= opts.minSharpness & ...
    outlierScore == 0;

if opts.excludeAutoSpikeOutliers
    autoSpikeUse = cleanAutoSpike & ~isOutlier;
else
    autoSpikeUse = cleanAutoSpike;
end

hardFpUse = hardFP & ( ...
    (isfinite(artifactScore) & artifactScore >= opts.minHardFpArtifactScore) | ...
    (isfinite(spikeScore) & spikeScore <= opts.maxHardFpSpikeScore) | ...
    (isfinite(artifactPenalty) & artifactPenalty >= opts.minHardFpArtifactPenalty));

autoNoSpikeUse = autoNoSpike;

trainLabel(autoSpikeUse) = 1;
trainWeight(autoSpikeUse) = opts.autoSpikeWeight;
useForTraining(autoSpikeUse) = true;
labelSource(autoSpikeUse) = "auto-spike-weak-conservative";

trainLabel(hardFpUse) = 0;
trainWeight(hardFpUse) = opts.hardFpWeight;
useForTraining(hardFpUse) = true;
labelSource(hardFpUse) = "hard-FP-weak-conservative";

trainLabel(autoNoSpikeUse) = 0;
trainWeight(autoNoSpikeUse) = opts.autoNoSpikeWeight;
useForTraining(autoNoSpikeUse) = true;
labelSource(autoNoSpikeUse) = "auto-no-spike-weak-conservative";

if opts.includeHumanReviewed
    trainLabel(humanSpike) = 1;
    trainWeight(humanSpike) = 1.0;
    useForTraining(humanSpike) = true;
    labelSource(humanSpike) = "human-spike";

    trainLabel(humanNoSpike) = 0;
    trainWeight(humanNoSpike) = 1.0;
    useForTraining(humanNoSpike) = true;
    labelSource(humanNoSpike) = "human-no-spike";
end

sourceStep6File = string(feedbackFile);
sourceStep6File = regexprep(sourceStep6File, '_autofeedback\.mat$', '.mat');

Tone = table();
Tone.sourceAutofeedbackFile = repmat(string(feedbackFile), N, 1);
Tone.sourceStep6File = repmat(sourceStep6File, N, 1);
Tone.rawFile = rawFile;
Tone.rowIndex = (1:N)';
Tone.eventSampleLocal = double(eventSampleLocal(:));
Tone.eventTimeSec = eventTimeCol;
Tone.probSpike = probSpike;
Tone.reviewLabel = reviewLabel;
Tone.pseudoLabel = pseudoLabel;
Tone.feedbackWeight = feedbackWeight;
Tone.autoSpikeOutlierScore = outlierScore;
Tone.isAutoSpikeOutlier = isOutlier;
Tone.trainLabel = trainLabel;
Tone.trainWeight = trainWeight;
Tone.useForTraining = useForTraining;
Tone.labelSource = labelSource;
Tone.passesConservativeAutoSpike = autoSpikeUse;
Tone.passesConservativeHardFP = hardFpUse;

scoreNames = {'spikeScore','artifactScore','reviewAidScore','spatialClusterScore', ...
    'regionalityScore','sharpnessScore','sharpnessWidthMs','artifactPenalty', ...
    'singleChannelPenalty','ecgCorrScore','eogCorrScore','spikeWaveCorr', ...
    'fieldFocalityScore','kurtosisScore'};
for ii = 1:numel(scoreNames)
    nm = scoreNames{ii};
    Tone.(nm) = get_numeric_col(T, nm, nan(N,1));
end
Tone.bestGfpRegion = get_string_col(T, 'bestGfpRegion', repmat("", N, 1));
Tone.templateSuggestion = get_string_col(T, 'templateSuggestion', repmat("", N, 1));
Tone.reviewFlags = get_string_col(T, 'reviewFlags', repmat("", N, 1));
end

function Ts = summarize_weak_table(T, fileName)
Ts = table();
Ts.file = string(fileName);
Ts.nEvents = height(T);
Ts.nUseForTraining = sum(T.useForTraining);
Ts.nTrainSpike = sum(T.useForTraining & T.trainLabel == 1);
Ts.nTrainNoSpike = sum(T.useForTraining & T.trainLabel == 0);
Ts.weightSpike = nansum_local(T.trainWeight(T.useForTraining & T.trainLabel == 1));
Ts.weightNoSpike = nansum_local(T.trainWeight(T.useForTraining & T.trainLabel == 0));
Ts.nAutoSpikeWeak = sum(contains(T.labelSource, "auto-spike-weak"));
Ts.nHardFpWeak = sum(contains(T.labelSource, "hard-FP-weak"));
Ts.nAutoNoSpikeWeak = sum(contains(T.labelSource, "auto-no-spike-weak"));
Ts.nHumanSpike = sum(T.labelSource == "human-spike");
Ts.nHumanNoSpike = sum(T.labelSource == "human-no-spike");
Ts.nAutoSpikeOutlier = sum(T.isAutoSpikeOutlier);
Ts.nIgnored = sum(~T.useForTraining);
end

function [outlierScore, isOutlier] = compute_auto_spike_outlier_score(T, pseudoLabel)
N = height(T);
outlierScore = zeros(N,1);
isOutlier = false(N,1);
if N == 0
    return;
end
isAutoSpike = strcmpi(cellstr(string(pseudoLabel)), 'auto-spike');
if sum(isAutoSpike) < 3
    return;
end
lowBad = {'probSpike','spikeScore','sharpnessScore','fieldFocalityScore','spikeWaveCorr'};
highBad = {'artifactScore','artifactPenalty','ecgCorrScore','eogCorrScore','sharpnessWidthMs'};
for mm = 1:numel(lowBad)
    nm = lowBad{mm};
    if ~ismember(nm, T.Properties.VariableNames), continue; end
    x = double(T.(nm));
    vals = x(isAutoSpike & isfinite(x));
    if numel(vals) < 3, continue; end
    q10 = prctile(vals, 10);
    outlierScore = outlierScore + double(isAutoSpike & isfinite(x) & x < q10);
end
for mm = 1:numel(highBad)
    nm = highBad{mm};
    if ~ismember(nm, T.Properties.VariableNames), continue; end
    x = double(T.(nm));
    vals = x(isAutoSpike & isfinite(x));
    if numel(vals) < 3, continue; end
    q90 = prctile(vals, 90);
    outlierScore = outlierScore + double(isAutoSpike & isfinite(x) & x > q90);
end
if ismember('spikeWaveCorr', T.Properties.VariableNames)
    x = double(T.spikeWaveCorr);
    outlierScore = outlierScore + double(isAutoSpike & isfinite(x) & x < 0.45);
end
if ismember('artifactScore', T.Properties.VariableNames)
    x = double(T.artifactScore);
    outlierScore = outlierScore + double(isAutoSpike & isfinite(x) & x > 0.35);
end
if ismember('sharpnessWidthMs', T.Properties.VariableNames)
    x = double(T.sharpnessWidthMs);
    outlierScore = outlierScore + double(isAutoSpike & isfinite(x) & x > 80);
end
isOutlier = isAutoSpike & outlierScore >= 2;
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
            x = x(:);
        catch
            x = defaultValue;
        end
        return;
    end
end
x = x(:);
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

function y = nansum_local(x)
x = x(isfinite(x));
if isempty(x)
    y = 0;
else
    y = sum(x);
end
end
