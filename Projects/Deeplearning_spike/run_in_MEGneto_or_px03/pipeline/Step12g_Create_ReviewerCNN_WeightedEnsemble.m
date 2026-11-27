%% Step12g_Create_ReviewerCNN_WeightedEnsemble.m
% Combine the previous reviewer CNN and the Manoj hard-negative CNN.
%
% IMPORTANT:
%   * Both the ensemble weight and its decision threshold are selected using
%     only the Manoj validation split.
%   * The selected ensemble is evaluated once on the unchanged Manoj test
%     split.
%   * A weight of 1.0 means hard-negative CNN only. If validation selects
%     1.0, the previous random-background CNN did not add useful information.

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

%% Load labels, metadata, and each model's normalization statistics
H = load(hardDatasetFile, 'y_val','y_test', ...
    'subject_id_val','subject_id_test','base_val','base_test','mu','sig');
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
if isfield(H,'subject_id_val') && numel(H.subject_id_val)==numel(yVal)
    subjectVal = string(H.subject_id_val(:));
else
    subjectVal = repmat("", numel(yVal), 1);
end
subjectTest = string(H.subject_id_test(:));
if isfield(H,'base_val') && numel(H.base_val)==numel(yVal)
    baseVal = string(H.base_val(:));
else
    baseVal = repmat("", numel(yVal), 1);
end
if isfield(H,'base_test') && numel(H.base_test)==numel(yTest)
    baseTest = string(H.base_test(:));
else
    baseTest = repmat("", numel(yTest), 1);
end

mHard = matfile(hardDatasetFile);
szVal = size(mHard, 'X_val');
szTest = size(mHard, 'X_test');
assert(szVal(1)==numel(yVal) && szTest(1)==numel(yTest), ...
    'X/label count mismatch in Manoj dataset.');
assert(szVal(2)==szTest(2) && szVal(3)==szTest(3), ...
    'Validation and test epoch dimensions differ.');
C = szTest(2);
T = szTest(3);

hardMu = reshape(single(H.mu), [1 C 1]);
hardSig = reshape(single(H.sig), [1 C 1]);
previousMu = reshape(single(P.mu), [1 C 1]);
previousSig = reshape(single(P.sig), [1 C 1]);
hardSig(hardSig==0 | ~isfinite(hardSig)) = 1;
previousSig(previousSig==0 | ~isfinite(previousSig)) = 1;

miniBatchSize = 128;
useGPU = canUseGPU;
thresholdGrid = (0:0.005:1)';
hardWeightGrid = (0:0.025:1)';
nBootstrap = 5000;
bootstrapSeed = 1207;

fprintf('Use GPU: %d\n', useGPU);
fprintf('Manoj validation: spike=%d | rejected=%d\n', ...
    sum(yVal==1), sum(yVal==0));
fprintf('Manoj test:       spike=%d | rejected=%d\n', ...
    sum(yTest==1), sum(yTest==0));

%% Generate predictions from the two component models
fprintf('\nPredicting with previous reviewer CNN...\n');
previousNet = load_model_network(previousModelFile);
pPreviousVal = predict_split(previousNet, mHard, 'X_val', ...
    numel(yVal), C, T, miniBatchSize, useGPU, true, ...
    hardMu, hardSig, previousMu, previousSig);
pPreviousTest = predict_split(previousNet, mHard, 'X_test', ...
    numel(yTest), C, T, miniBatchSize, useGPU, true, ...
    hardMu, hardSig, previousMu, previousSig);
clear previousNet

fprintf('Predicting with Manoj hard-negative CNN...\n');
hardNet = load_model_network(hardModelFile);
pHardVal = predict_split(hardNet, mHard, 'X_val', ...
    numel(yVal), C, T, miniBatchSize, useGPU, false, ...
    hardMu, hardSig, previousMu, previousSig);
pHardTest = predict_split(hardNet, mHard, 'X_test', ...
    numel(yTest), C, T, miniBatchSize, useGPU, false, ...
    hardMu, hardSig, previousMu, previousSig);
clear hardNet

assert(all(isfinite(pPreviousVal)) && all(isfinite(pPreviousTest)) && ...
    all(isfinite(pHardVal)) && all(isfinite(pHardTest)), ...
    'At least one prediction vector contains nonfinite values.');

%% Select each single-model threshold on validation only
[previousThreshold, previousValBA] = select_threshold_by_ba( ...
    yVal, pPreviousVal, thresholdGrid);
[hardThreshold, hardValBA] = select_threshold_by_ba( ...
    yVal, pHardVal, thresholdGrid);

%% Select weighted ensemble on validation only
% pEnsemble = hardWeight*pHard + (1-hardWeight)*pPrevious
[ensembleHardWeight, ensembleThreshold, ensembleValBA, Search] = ...
    select_weighted_ensemble(yVal, pPreviousVal, pHardVal, ...
    hardWeightGrid, thresholdGrid);

pEnsembleVal = ensembleHardWeight*pHardVal + ...
    (1-ensembleHardWeight)*pPreviousVal;
pEnsembleTest = ensembleHardWeight*pHardTest + ...
    (1-ensembleHardWeight)*pPreviousTest;

fprintf('\nSelected ensemble from validation only:\n');
fprintf('  Hard-negative CNN weight: %.3f\n', ensembleHardWeight);
fprintf('  Previous reviewer CNN weight: %.3f\n', 1-ensembleHardWeight);
fprintf('  Ensemble threshold: %.3f\n', ensembleThreshold);
fprintf('  Validation balanced accuracy: %.3f\n', ensembleValBA);

%% Test-set evaluation
modelNames = [
    "Previous reviewer CNN (random-background training)"
    "Manoj hard-negative CNN"
    "Validation-tuned weighted ensemble"
    ];
modelScores = {pPreviousTest; pHardTest; pEnsembleTest};
modelThresholds = [previousThreshold; hardThreshold; ensembleThreshold];
validationBA = [previousValBA; hardValBA; ensembleValBA];
hardWeights = [0; 1; ensembleHardWeight];

Metrics = table();
for mm = 1:numel(modelNames)
    testStats = threshold_metrics(yTest, modelScores{mm}, modelThresholds(mm));
    subjectStats = subject_macro_metrics( ...
        yTest, modelScores{mm}, subjectTest, modelThresholds(mm));
    auroc = safe_auc_roc(yTest, modelScores{mm});
    ap = average_precision(yTest, modelScores{mm});

    one = table(modelNames(mm), hardWeights(mm), modelThresholds(mm), ...
        validationBA(mm), testStats.Accuracy, testStats.BalancedAccuracy, ...
        testStats.Sensitivity, testStats.Specificity, testStats.Precision, ...
        testStats.F1, auroc, ap, subjectStats.BalancedAccuracy, ...
        subjectStats.Sensitivity, subjectStats.Specificity, ...
        testStats.TP, testStats.FP, testStats.TN, testStats.FN, ...
        'VariableNames', {'Model','HardNegativeWeight','ValidationThreshold', ...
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
end

disp(Metrics(:, {'Model','HardNegativeWeight','ValidationThreshold', ...
    'TestBalancedAccuracy','TestSensitivity','TestSpecificity', ...
    'TestPrecision','TestF1','TestAUROC','TestAveragePrecision', ...
    'SubjectMacroBalancedAccuracy'}));

%% Paired subject-level bootstrap: ensemble minus hard-negative CNN
% Thresholds and ensemble weight remain fixed at their validation-selected
% values throughout the bootstrap.
rng(bootstrapSeed, 'twister');
[difference, ci, bootstrapDifferences] = paired_subject_bootstrap_ba( ...
    yTest, pHardTest, hardThreshold, pEnsembleTest, ensembleThreshold, ...
    subjectTest, nBootstrap);

BootstrapComparison = table( ...
    "Weighted ensemble minus Manoj hard-negative CNN", ...
    difference, ci(1), ci(2), nBootstrap, ...
    'VariableNames', {'Comparison','SubjectMacroBADifference', ...
    'CI95Lower','CI95Upper','BootstrapSamples'});
disp(BootstrapComparison);

%% Save outputs
ValidationPredictions = table((1:numel(yVal))', yVal, subjectVal, baseVal, ...
    pPreviousVal, pHardVal, pEnsembleVal, ...
    'VariableNames', {'EpochIndex','yTrue','Subject','Base', ...
    'PreviousReviewerCNN_pSpike','ManojHardNegativeCNN_pSpike', ...
    'WeightedEnsemble_pSpike'});

TestPredictions = table((1:numel(yTest))', yTest, subjectTest, baseTest, ...
    pPreviousTest, pHardTest, pEnsembleTest, ...
    double(pPreviousTest>=previousThreshold), ...
    double(pHardTest>=hardThreshold), ...
    double(pEnsembleTest>=ensembleThreshold), ...
    'VariableNames', {'EpochIndex','yTrue','Subject','Base', ...
    'PreviousReviewerCNN_pSpike','ManojHardNegativeCNN_pSpike', ...
    'WeightedEnsemble_pSpike','PreviousReviewerCNN_Prediction', ...
    'ManojHardNegativeCNN_Prediction','WeightedEnsemble_Prediction'});

metricsCsv = fullfile(outDir, 'ReviewerCNN_WeightedEnsemble_Metrics.csv');
searchCsv = fullfile(outDir, 'ReviewerCNN_WeightedEnsemble_ValidationSearch.csv');
bootstrapCsv = fullfile(outDir, 'ReviewerCNN_WeightedEnsemble_Bootstrap.csv');
validationCsv = fullfile(outDir, 'ReviewerCNN_WeightedEnsemble_ValidationPredictions.csv');
testCsv = fullfile(outDir, 'ReviewerCNN_WeightedEnsemble_TestPredictions.csv');
outMat = fullfile(outDir, 'ReviewerCNN_WeightedEnsemble_Comparison.mat');

writetable(Metrics, metricsCsv);
writetable(Search, searchCsv);
writetable(BootstrapComparison, bootstrapCsv);
writetable(ValidationPredictions, validationCsv);
writetable(TestPredictions, testCsv);
save(outMat, 'Metrics','Search','BootstrapComparison', ...
    'ValidationPredictions','TestPredictions','bootstrapDifferences', ...
    'hardDatasetFile','previousDatasetFile','previousModelFile', ...
    'hardModelFile','thresholdGrid','hardWeightGrid','bootstrapSeed');

fprintf('\nSaved ensemble analysis:\n%s\n%s\n%s\n%s\n%s\n%s\n', ...
    metricsCsv, searchCsv, bootstrapCsv, validationCsv, testCsv, outMat);

if ensembleHardWeight >= 1-1e-12
    fprintf(['\nInterpretation: validation selected the hard-negative CNN ', ...
        'alone; the previous reviewer CNN did not improve this ensemble.\n']);
elseif Metrics.TestBalancedAccuracy(3) > Metrics.TestBalancedAccuracy(2)
    fprintf(['\nInterpretation: the weighted ensemble improved test balanced ', ...
        'accuracy over the hard-negative CNN in this evaluation.\n']);
else
    fprintf(['\nInterpretation: validation selected a mixed ensemble, but it ', ...
        'did not improve test balanced accuracy over the hard-negative CNN.\n']);
end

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
    last = min(first+batchSize-1, N);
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
        X = bsxfun(@plus, bsxfun(@times, X, sourceSig), sourceMu);
        X = bsxfun(@rdivide, bsxfun(@minus, X, targetMu), targetSig);
    end

    dlX = make_dlX_for_model(net, X, C, T, useGPU);
    dlY = predict(net, dlX);
    probabilities = probabilities_from_output(gather(extractdata(dlY)));
    if size(probabilities,1)==2
        pSpike(idx) = probabilities(2,:)';
    elseif size(probabilities,2)==2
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
if size(P,1)==2
    if any(P(:)<0) || any(P(:)>1) || max(abs(sum(P,1)-1))>1e-3
        P = exp(bsxfun(@minus, P, max(P,[],1)));
        P = bsxfun(@rdivide, P, sum(P,1)+eps);
    end
elseif size(P,2)==2
    if any(P(:)<0) || any(P(:)>1) || max(abs(sum(P,2)-1))>1e-3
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

function [bestWeight, bestThreshold, bestBA, Search] = ...
    select_weighted_ensemble(y, pPrevious, pHard, weightGrid, thresholdGrid)
nWeights = numel(weightGrid);
selectedThreshold = nan(nWeights,1);
selectedBA = nan(nWeights,1);
for ww = 1:nWeights
    weight = weightGrid(ww);
    p = weight*pHard + (1-weight)*pPrevious;
    [selectedThreshold(ww), selectedBA(ww)] = ...
        select_threshold_by_ba(y, p, thresholdGrid);
end

bestBA = max(selectedBA);
% Prefer the larger hard-negative weight when validation BA ties. This
% avoids adding the older model unless it provides measurable benefit.
candidates = find(abs(selectedBA-bestBA) < 1e-12);
[~, rel] = max(weightGrid(candidates));
idx = candidates(rel);
bestWeight = weightGrid(idx);
bestThreshold = selectedThreshold(idx);
Search = table(weightGrid, 1-weightGrid, selectedThreshold, selectedBA, ...
    'VariableNames', {'HardNegativeWeight','PreviousReviewerWeight', ...
    'SelectedThreshold','ValidationBalancedAccuracy'});
end

function S = threshold_metrics(y, p, threshold)
y = double(y(:));
pred = double(p(:)>=threshold);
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
    use = subjects==uniqueSubjects(ii);
    one = threshold_metrics(y(use), p(use), threshold);
    sens(ii) = one.Sensitivity;
    spec(ii) = one.Specificity;
    ba(ii) = one.BalancedAccuracy;
end
S.Sensitivity = mean(sens, 'omitnan');
S.Specificity = mean(spec, 'omitnan');
S.BalancedAccuracy = mean(ba, 'omitnan');
end

function [pointDifference, ci, boot] = paired_subject_bootstrap_ba( ...
    y, pA, thresholdA, pB, thresholdB, subjects, nBootstrap)
uniqueSubjects = unique(subjects, 'stable');
nSubjects = numel(uniqueSubjects);
baA = nan(nSubjects,1);
baB = nan(nSubjects,1);
for ii = 1:nSubjects
    use = subjects==uniqueSubjects(ii);
    sA = threshold_metrics(y(use), pA(use), thresholdA);
    sB = threshold_metrics(y(use), pB(use), thresholdB);
    baA(ii) = sA.BalancedAccuracy;
    baB(ii) = sB.BalancedAccuracy;
end
pairedDifference = baB-baA;
pointDifference = mean(pairedDifference, 'omitnan');
boot = nan(nBootstrap,1);
for bb = 1:nBootstrap
    sampled = randi(nSubjects, nSubjects, 1);
    boot(bb) = mean(pairedDifference(sampled), 'omitnan');
end
ci = prctile(boot, [2.5 97.5]);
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
ys = y(order)==1;
tp = cumsum(ys);
fp = cumsum(~ys);
precision = tp ./ max(tp+fp, 1);
recall = tp ./ max(sum(ys), 1);
ap = sum((recall-[0; recall(1:end-1)]) .* precision);
end

function value = safe_div(a, b)
if b==0
    value = NaN;
else
    value = a/b;
end
end
