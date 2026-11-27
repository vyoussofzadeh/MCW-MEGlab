%% Step12f_Compare_ReviewerCNN_vs_ManojHardNegative.m
% Compare the previous reviewer-trained CNN and the Manoj hard-negative CNN
% on the SAME Manoj validation/test epochs.
%
% Each model receives data normalized with the statistics used for its own
% training dataset. Thresholds are selected independently on the Manoj
% validation split, then applied once to the untouched Manoj test split.

clc;
clear;

%% Paths
hardDatasetFile = ['/data/MEG/Research/SpikeDetection/DL_model/', ...
    'dataset_DL_ready_candidateRejected_ManojOnly_', ...
    'win_m250_p500_bp5_50.mat'];
previousDatasetFile = ['/data/MEG/Research/SpikeDetection/DL_model/', ...
    'dataset_DL_ready_reviewer_supervised_win_m250_p500_bp5_50.mat'];

previousModelFile = ['/data/MEG/Research/SpikeDetection/DL_modeloutput/', ...
    'model_outputs_gt75_bp5_50_m250_p500/', ...
    'Step12e_model_reviewer_supervised_fromscratch.mat'];
hardModelFile = ['/data/MEG/Research/SpikeDetection/DL_modeloutput/', ...
    'model_outputs_gt75_bp5_50_m250_p500/', ...
    'Step12e_model_reviewer_hardnegative_ManojOnly_fromscratch.mat'];

outDir = ['/data/MEG/Research/SpikeDetection/DL_modeloutput/', ...
    'reviewer_supervised_training/manoj_hardnegative_comparison'];

assert(isfile(hardDatasetFile), 'Missing Manoj dataset: %s', hardDatasetFile);
assert(isfile(previousDatasetFile), ...
    'Missing previous reviewer dataset: %s', previousDatasetFile);
assert(isfile(previousModelFile), ...
    'Missing previous reviewer model: %s', previousModelFile);
assert(isfile(hardModelFile), ...
    'Missing Manoj hard-negative model: %s', hardModelFile);
if ~isfolder(outDir)
    mkdir(outDir);
end

%% Load labels, metadata, and normalization statistics
H = load(hardDatasetFile, 'y_val','y_test', ...
    'subject_id_val','subject_id_test','base_test','mu','sig');
P = load(previousDatasetFile, 'mu','sig');

requiredHard = {'y_val','y_test','subject_id_test','mu','sig'};
for ii = 1:numel(requiredHard)
    assert(isfield(H, requiredHard{ii}), ...
        'Manoj dataset is missing %s.', requiredHard{ii});
end
assert(isfield(P,'mu') && isfield(P,'sig'), ...
    'Previous reviewer dataset is missing mu/sig.');

yVal = double(H.y_val(:));
yTest = double(H.y_test(:));
subjectTest = string(H.subject_id_test(:));
if isfield(H, 'base_test') && numel(H.base_test) == numel(yTest)
    baseTest = string(H.base_test(:));
else
    baseTest = repmat("", numel(yTest), 1);
end

mHard = matfile(hardDatasetFile);
szVal = size(mHard, 'X_val');
szTest = size(mHard, 'X_test');
assert(szVal(1) == numel(yVal) && szTest(1) == numel(yTest), ...
    'X/label count mismatch in Manoj dataset.');
assert(szVal(2) == szTest(2) && szVal(3) == szTest(3), ...
    'Validation and test epoch dimensions differ.');
C = szTest(2);
T = szTest(3);

hardMu = reshape(single(H.mu), [1 C 1]);
hardSig = reshape(single(H.sig), [1 C 1]);
previousMu = reshape(single(P.mu), [1 C 1]);
previousSig = reshape(single(P.sig), [1 C 1]);
hardSig(hardSig == 0 | ~isfinite(hardSig)) = 1;
previousSig(previousSig == 0 | ~isfinite(previousSig)) = 1;

miniBatchSize = 128;
useGPU = canUseGPU;
thresholdGrid = (0:0.005:1)';

fprintf('Use GPU: %d\n', useGPU);
fprintf('Manoj validation: spike=%d | rejected=%d\n', ...
    sum(yVal==1), sum(yVal==0));
fprintf('Manoj test:       spike=%d | rejected=%d\n', ...
    sum(yTest==1), sum(yTest==0));

%% Model definitions
modelNames = {
    'Previous reviewer CNN (random-background training)'
    'Manoj hard-negative CNN'
    };
modelFiles = {previousModelFile; hardModelFile};
renormalizeForModel = [true; false];

Metrics = table();
Predictions = table((1:numel(yTest))', yTest, subjectTest, baseTest, ...
    'VariableNames', {'EpochIndex','yTrue','Subject','Base'});

%% Evaluate both models on the same validation/test examples
for mm = 1:numel(modelFiles)
    fprintf('\nEvaluating: %s\n', modelNames{mm});
    net = load_model_network(modelFiles{mm});

    pVal = predict_split(net, mHard, 'X_val', numel(yVal), C, T, ...
        miniBatchSize, useGPU, renormalizeForModel(mm), ...
        hardMu, hardSig, previousMu, previousSig);
    pTest = predict_split(net, mHard, 'X_test', numel(yTest), C, T, ...
        miniBatchSize, useGPU, renormalizeForModel(mm), ...
        hardMu, hardSig, previousMu, previousSig);

    [threshold, bestValBA] = select_threshold_by_ba( ...
        yVal, pVal, thresholdGrid);
    testStats = threshold_metrics(yTest, pTest, threshold);
    subjectStats = subject_macro_metrics( ...
        yTest, pTest, subjectTest, threshold);
    auroc = safe_auc_roc(yTest, pTest);
    ap = average_precision(yTest, pTest);

    one = table(string(modelNames{mm}), string(modelFiles{mm}), ...
        threshold, bestValBA, testStats.Accuracy, ...
        testStats.BalancedAccuracy, testStats.Sensitivity, ...
        testStats.Specificity, testStats.Precision, testStats.F1, ...
        auroc, ap, subjectStats.BalancedAccuracy, ...
        subjectStats.Sensitivity, subjectStats.Specificity, ...
        testStats.TP, testStats.FP, testStats.TN, testStats.FN, ...
        'VariableNames', {'Model','ModelFile','ValidationThreshold', ...
        'ValidationBalancedAccuracy','TestAccuracy','TestBalancedAccuracy', ...
        'TestSensitivity','TestSpecificity','TestPrecision','TestF1', ...
        'TestAUROC','TestAveragePrecision','SubjectMacroBalancedAccuracy', ...
        'SubjectMacroSensitivity','SubjectMacroSpecificity', ...
        'TP','FP','TN','FN'});
    if isempty(Metrics)
        Metrics = one;
    else
        Metrics = [Metrics; one]; %#ok<AGROW>
    end

    if mm == 1
        Predictions.PreviousReviewerCNN_pSpike = pTest;
    else
        Predictions.ManojHardNegativeCNN_pSpike = pTest;
    end
end

disp(Metrics(:, {'Model','ValidationThreshold', ...
    'TestBalancedAccuracy','TestSensitivity','TestSpecificity', ...
    'TestPrecision','TestF1','TestAUROC','TestAveragePrecision', ...
    'SubjectMacroBalancedAccuracy'}));

%% Save comparison
metricsCsv = fullfile(outDir, ...
    'ReviewerCNN_vs_ManojHardNegative_Metrics.csv');
predCsv = fullfile(outDir, ...
    'ReviewerCNN_vs_ManojHardNegative_Predictions.csv');
outMat = fullfile(outDir, ...
    'ReviewerCNN_vs_ManojHardNegative_Comparison.mat');

writetable(Metrics, metricsCsv);
writetable(Predictions, predCsv);
save(outMat, 'Metrics','Predictions','hardDatasetFile', ...
    'previousDatasetFile','previousModelFile','hardModelFile');

fprintf('\nSaved comparison:\n%s\n%s\n%s\n', ...
    metricsCsv, predCsv, outMat);

%% Local functions
function net = load_model_network(modelFile)
M = load(modelFile);
fields = {'bestNet','netFinal','net','trainedNet','model'};
net = [];
for ii = 1:numel(fields)
    if isfield(M, fields{ii}) && isa(M.(fields{ii}), 'dlnetwork')
        net = M.(fields{ii});
        break;
    end
end
if isempty(net)
    error('No dlnetwork found in model file: %s', modelFile);
end
end

function pSpike = predict_split(net, mData, xVar, N, C, T, ...
    batchSize, useGPU, renormalize, sourceMu, sourceSig, targetMu, targetSig)
pSpike = nan(N,1);
for first = 1:batchSize:N
    last = min(first + batchSize - 1, N);
    idx = first:last;
    switch xVar
        case 'X_val'
            X = single(mData.X_val(idx,:,:));
        case 'X_test'
            X = single(mData.X_test(idx,:,:));
        otherwise
            error('Unsupported split variable: %s', xVar);
    end

    if renormalize
        % Undo Manoj-dataset normalization, then apply the normalization
        % used to train the previous reviewer CNN.
        X = bsxfun(@plus, bsxfun(@times, X, sourceSig), sourceMu);
        X = bsxfun(@rdivide, bsxfun(@minus, X, targetMu), targetSig);
    end

    dlX = make_dlX_for_model(net, X, C, T, useGPU);
    dlY = predict(net, dlX);
    probabilities = gather(extractdata(dlY));
    probabilities = probabilities_from_output(probabilities);
    if size(probabilities,1) == 2
        pSpike(idx) = probabilities(2,:)';
    elseif size(probabilities,2) == 2
        pSpike(idx) = probabilities(:,2);
    else
        error('Unexpected model output size: [%s]', ...
            num2str(size(probabilities)));
    end
end
end

function dlX = make_dlX_for_model(net, X, C, T, useGPU)
inputClass = class(net.Layers(1));
B = size(X,1);
if contains(inputClass, 'ImageInputLayer')
    X = reshape(single(X), [B C T 1]);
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

function P = probabilities_from_output(P)
if size(P,1) == 2
    if any(P(:)<0) || any(P(:)>1) || ...
            max(abs(sum(P,1)-1)) > 1e-3
        P = exp(bsxfun(@minus, P, max(P,[],1)));
        P = bsxfun(@rdivide, P, sum(P,1)+eps);
    end
elseif size(P,2) == 2
    if any(P(:)<0) || any(P(:)>1) || ...
            max(abs(sum(P,2)-1)) > 1e-3
        P = exp(bsxfun(@minus, P, max(P,[],2)));
        P = bsxfun(@rdivide, P, sum(P,2)+eps);
    end
else
    error('Unexpected model output size: [%s]', num2str(size(P)));
end
end

function [bestThreshold, bestBA] = select_threshold_by_ba(y, p, grid)
ba = nan(numel(grid),1);
for ii = 1:numel(grid)
    S = threshold_metrics(y, p, grid(ii));
    ba(ii) = S.BalancedAccuracy;
end
[bestBA, idx] = max(ba);
bestThreshold = grid(idx);
end

function S = threshold_metrics(y, p, threshold)
y = double(y(:));
pred = double(p(:) >= threshold);
S.TP = sum(pred==1 & y==1);
S.TN = sum(pred==0 & y==0);
S.FP = sum(pred==1 & y==0);
S.FN = sum(pred==0 & y==1);
S.Accuracy = safe_div(S.TP+S.TN, numel(y));
S.Sensitivity = safe_div(S.TP, S.TP+S.FN);
S.Specificity = safe_div(S.TN, S.TN+S.FP);
S.Precision = safe_div(S.TP, S.TP+S.FP);
S.F1 = safe_div(2*S.Precision*S.Sensitivity, ...
    S.Precision+S.Sensitivity);
S.BalancedAccuracy = mean([S.Sensitivity S.Specificity], 'omitnan');
end

function S = subject_macro_metrics(y, p, subjects, threshold)
uniqueSubjects = unique(subjects, 'stable');
sens = nan(numel(uniqueSubjects),1);
spec = nan(numel(uniqueSubjects),1);
ba = nan(numel(uniqueSubjects),1);
for ii = 1:numel(uniqueSubjects)
    use = subjects == uniqueSubjects(ii);
    one = threshold_metrics(y(use), p(use), threshold);
    sens(ii) = one.Sensitivity;
    spec(ii) = one.Specificity;
    ba(ii) = one.BalancedAccuracy;
end
S.Sensitivity = mean(sens, 'omitnan');
S.Specificity = mean(spec, 'omitnan');
S.BalancedAccuracy = mean(ba, 'omitnan');
end

function auc = safe_auc_roc(y, p)
try
    [~,~,~,auc] = perfcurve(y, p, 1);
catch
    pos = p(y==1);
    neg = p(y==0);
    comparisons = bsxfun(@minus, pos(:), neg(:)');
    auc = mean(comparisons(:)>0) + 0.5*mean(comparisons(:)==0);
end
end

function ap = average_precision(y, p)
y = double(y(:));
p = double(p(:));
[~, order] = sort(p, 'descend');
ys = y(order) == 1;
tp = cumsum(ys);
fp = cumsum(~ys);
precision = tp ./ max(tp+fp, 1);
recall = tp ./ max(sum(ys), 1);
ap = sum((recall - [0; recall(1:end-1)]) .* precision);
end

function value = safe_div(a, b)
if b == 0
    value = NaN;
else
    value = a/b;
end
end
