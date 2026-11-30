function evaluation = Step8d_Evaluate_Base_Vs_Finetuned(opts)
% STEP8D_EVALUATE_BASE_VS_FINETUNED
% Compare the saved pre-fine-tuning and fine-tuned probabilities on the
% same validation and locked test epochs.
%
% Required:
%   opts.fineTunedModelFile - MAT file containing pVal0, pVal, pTest0,
%                             and pTest
%   opts.datasetFile        - MAT file containing y_val and y_test
%
% Optional:
%   opts.threshold          - fixed probability threshold (default 0.5)
%   opts.outputFile         - MAT file for complete results
%   opts.outputCsv          - CSV file for the summary table
%
% The p*0 variables are predictions before fine-tuning. This permits an
% exact paired comparison without loading X_val/X_test or rerunning either
% network.

arguments
    opts.fineTunedModelFile (1,:) char
    opts.datasetFile (1,:) char
    opts.threshold (1,1) double {mustBeFinite,mustBeGreaterThanOrEqual(opts.threshold,0),mustBeLessThanOrEqual(opts.threshold,1)} = 0.5
    opts.outputFile (1,:) char = ''
    opts.outputCsv (1,:) char = ''
end

assert(isfile(opts.fineTunedModelFile), ...
    'Fine-tuned model file not found: %s', opts.fineTunedModelFile);
assert(isfile(opts.datasetFile), ...
    'Dataset file not found: %s', opts.datasetFile);

P = load(opts.fineTunedModelFile, ...
    'pVal0', 'pVal', 'pTest0', 'pTest', ...
    'valAcc0', 'valAcc', 'testAcc0', 'testAcc');

requiredPredictionFields = {'pVal0','pVal','pTest0','pTest'};
for k = 1:numel(requiredPredictionFields)
    assert(isfield(P, requiredPredictionFields{k}), ...
        'Missing %s in %s.', ...
        requiredPredictionFields{k}, opts.fineTunedModelFile);
end

D = load(opts.datasetFile, ...
    'y_val', 'y_test', 'subject_id_val', 'subject_id_test', ...
    'base_val', 'base_test');

assert(isfield(D, 'y_val') && isfield(D, 'y_test'), ...
    'Dataset must contain y_val and y_test.');

yVal = validate_labels(D.y_val, 'y_val');
yTest = validate_labels(D.y_test, 'y_test');

pValBase = validate_scores(P.pVal0, yVal, 'pVal0');
pValFine = validate_scores(P.pVal, yVal, 'pVal');
pTestBase = validate_scores(P.pTest0, yTest, 'pTest0');
pTestFine = validate_scores(P.pTest, yTest, 'pTest');

threshold = opts.threshold;

evaluation = struct();
evaluation.created = datestr(now, 30); %#ok<DATST>
evaluation.fineTunedModelFile = opts.fineTunedModelFile;
evaluation.datasetFile = opts.datasetFile;
evaluation.threshold = threshold;
evaluation.positiveClass = 1;
evaluation.negativeClass = 0;

evaluation.base.validation = make_result(yVal, pValBase, threshold);
evaluation.fineTuned.validation = make_result(yVal, pValFine, threshold);
evaluation.base.test = make_result(yTest, pTestBase, threshold);
evaluation.fineTuned.test = make_result(yTest, pTestFine, threshold);

if isfield(D, 'subject_id_val')
    evaluation.validationSubjectId = D.subject_id_val(:);
end
if isfield(D, 'subject_id_test')
    evaluation.testSubjectId = D.subject_id_test(:);
end
if isfield(D, 'base_val')
    evaluation.validationRecording = D.base_val(:);
end
if isfield(D, 'base_test')
    evaluation.testRecording = D.base_test(:);
end

evaluation.validationTable = metric_table( ...
    evaluation.base.validation.metrics, ...
    evaluation.fineTuned.validation.metrics);

evaluation.testTable = metric_table( ...
    evaluation.base.test.metrics, ...
    evaluation.fineTuned.test.metrics);

evaluation.testDifference = metric_difference( ...
    evaluation.base.test.metrics, ...
    evaluation.fineTuned.test.metrics);

fprintf('\nValidation metrics (threshold %.3f)\n', threshold);
disp(evaluation.validationTable)

fprintf('\nLocked test metrics (threshold %.3f)\n', threshold);
disp(evaluation.testTable)

fprintf('\nFine-tuned minus base, locked test set\n');
disp(struct2table(evaluation.testDifference))

if ~isempty(opts.outputFile)
    outputFolder = fileparts(opts.outputFile);
    if ~isempty(outputFolder) && ~exist(outputFolder, 'dir')
        mkdir(outputFolder);
    end
    save(opts.outputFile, 'evaluation', '-v7.3');
    fprintf('Saved evaluation: %s\n', opts.outputFile);
end

if ~isempty(opts.outputCsv)
    outputFolder = fileparts(opts.outputCsv);
    if ~isempty(outputFolder) && ~exist(outputFolder, 'dir')
        mkdir(outputFolder);
    end
    writetable(evaluation.testTable, opts.outputCsv, ...
        'WriteRowNames', true);
    fprintf('Saved test summary: %s\n', opts.outputCsv);
end
end

function result = make_result(yTrue, spikeScore, threshold)
result = struct();
result.yTrue = yTrue;
result.spikeScore = spikeScore;
result.yPred = spikeScore >= threshold;
result.metrics = calculate_metrics(yTrue, spikeScore, threshold);
[result.roc.falsePositiveRate, result.roc.truePositiveRate, ...
    result.roc.thresholds] = binary_curve(yTrue, spikeScore);
[result.pr.recall, result.pr.precision, result.pr.thresholds] = ...
    precision_recall_curve(yTrue, spikeScore);
end

function M = calculate_metrics(yTrue, score, threshold)
yPred = score >= threshold;

TP = sum( yTrue &  yPred);
TN = sum(~yTrue & ~yPred);
FP = sum(~yTrue &  yPred);
FN = sum( yTrue & ~yPred);

M = struct();
M.N = numel(yTrue);
M.Spikes = sum(yTrue);
M.NoSpikes = sum(~yTrue);
M.Threshold = threshold;
M.TP = TP;
M.TN = TN;
M.FP = FP;
M.FN = FN;
M.Accuracy = safe_divide(TP + TN, M.N);
M.Sensitivity = safe_divide(TP, TP + FN);
M.Specificity = safe_divide(TN, TN + FP);
M.Precision = safe_divide(TP, TP + FP);
M.NPV = safe_divide(TN, TN + FN);
M.F1 = safe_divide(2 * TP, 2 * TP + FP + FN);
M.BalancedAccuracy = (M.Sensitivity + M.Specificity) / 2;
M.MCC = safe_divide(TP * TN - FP * FN, ...
    sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN)));

probability = min(max(score, eps), 1 - eps);
M.LogLoss = -mean( ...
    double(yTrue) .* log(probability) + ...
    double(~yTrue) .* log(1 - probability));
M.BrierScore = mean((probability - double(yTrue)).^2);

[fpr, tpr] = binary_curve(yTrue, score);
M.AUROC = trapz(fpr, tpr);

[recall, precision] = precision_recall_curve(yTrue, score);
M.AUPRC = trapz(recall, precision);
M.AveragePrecision = sum(diff(recall) .* precision(2:end));
end

function [fpr, tpr, thresholds] = binary_curve(yTrue, score)
[sortedScore, order] = sort(score, 'descend');
sortedLabel = yTrue(order);

isGroupEnd = [diff(sortedScore) ~= 0; true];
TP = cumsum(sortedLabel);
FP = cumsum(~sortedLabel);

TP = TP(isGroupEnd);
FP = FP(isGroupEnd);
thresholds = sortedScore(isGroupEnd);

positiveCount = sum(yTrue);
negativeCount = sum(~yTrue);
assert(positiveCount > 0 && negativeCount > 0, ...
    'Both classes are required to calculate AUROC.');

tpr = [0; TP / positiveCount; 1];
fpr = [0; FP / negativeCount; 1];
thresholds = [Inf; thresholds; -Inf];
end

function [recall, precision, thresholds] = ...
        precision_recall_curve(yTrue, score)
[sortedScore, order] = sort(score, 'descend');
sortedLabel = yTrue(order);

isGroupEnd = [diff(sortedScore) ~= 0; true];
TP = cumsum(sortedLabel);
FP = cumsum(~sortedLabel);

TP = TP(isGroupEnd);
FP = FP(isGroupEnd);
thresholds = sortedScore(isGroupEnd);

positiveCount = sum(yTrue);
assert(positiveCount > 0, ...
    'Positive examples are required to calculate AUPRC.');

recall = [0; TP / positiveCount];
precision = [1; TP ./ max(TP + FP, 1)];
thresholds = [Inf; thresholds];
end

function T = metric_table(baseMetrics, fineMetrics)
T = struct2table([baseMetrics; fineMetrics], ...
    'RowNames', {'Base','FineTuned'});
end

function difference = metric_difference(baseMetrics, fineMetrics)
reported = { ...
    'Accuracy','Sensitivity','Specificity','Precision','NPV','F1', ...
    'BalancedAccuracy','MCC','AUROC','AUPRC','AveragePrecision', ...
    'LogLoss','BrierScore'};

difference = struct();
for k = 1:numel(reported)
    name = reported{k};
    difference.(name) = fineMetrics.(name) - baseMetrics.(name);
end
end

function labels = validate_labels(labels, variableName)
labels = double(labels(:));
assert(all(isfinite(labels)), '%s contains nonfinite labels.', variableName);
assert(all(ismember(unique(labels), [0 1])), ...
    '%s must contain only 0=no-spike and 1=spike.', variableName);
labels = logical(labels);
end

function scores = validate_scores(scores, labels, variableName)
scores = double(scores(:));
assert(numel(scores) == numel(labels), ...
    '%s contains %d scores but the label vector contains %d values.', ...
    variableName, numel(scores), numel(labels));
assert(all(isfinite(scores)), '%s contains nonfinite values.', variableName);
assert(all(scores >= 0 & scores <= 1), ...
    '%s must contain spike probabilities between zero and one.', ...
    variableName);
end

function value = safe_divide(numerator, denominator)
if denominator == 0
    value = NaN;
else
    value = numerator / denominator;
end
end
