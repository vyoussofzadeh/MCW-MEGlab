function results = Step12e_Train_Reviewer_Supervised_CNN_FromScratch(optsIn)
%% ------------------------------------------------------------------------
% Step12e_Train_Reviewer_Supervised_CNN_FromScratch.m
%
% Train a fresh SpikeScout CNN using reviewer-final supervised epochs.
% Training starts from random weights using the Step5 architecture template.
% The default mode selects checkpoints on reviewer validation data.
% Set evaluateHeldOutTest=false to tune without a reviewer test split.
% Set fixedEpochTraining=true to refit for numEpochs without a validation
% split. Fixed-epoch refits use the final network and defer test access.
% -------------------------------------------------------------------------

clc;
if nargin < 1 || isempty(optsIn)
    optsIn = struct();
end

%% ======================== USER SETTINGS =================================

opts.reviewerDatasetFile = '/data/MEG/Research/SpikeDetection/DL_model/dataset_DL_ready_reviewer_supervised_win_m250_p500_bp5_50.mat';

% Step5 is used only to copy the architecture. Its learned weights are reset.
opts.architectureModelFile = '/data/MEG/Research/SpikeDetection/DL_model/Step5_lowmem_CNN1D_bp5_50_m250_p500_20260604_134703.mat';
opts.modelFile = opts.architectureModelFile;  % kept only for compatibility with older saved fields
opts.originalDatasetFile = '';
opts.outModel = '/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500/Step12e_model_reviewer_supervised_fromscratch.mat';

opts.numEpochs = 40;
opts.miniBatchSize = 32;
opts.learnRate = 1e-4;
opts.rngSeed = 20260818;

% Training-only augmentation. A single sign is applied to every channel and
% time sample in a selected epoch; validation and test data are unchanged.
opts.usePolarityAugmentation = false;
opts.polarityFlipProbability = 0.50;
opts.polarityRngSeed = 20260819;

% Keep this false for the pure reviewer-supervised from-scratch experiment.
opts.useReplay = false;
opts.replayPerReviewer = 0;
opts.maxReplayPerEpoch = 0;
opts.balanceReplayClasses = true;

% Reviewer train split is usually close to balanced if Step12a used 1:1 background.
opts.balanceReviewerTrainClasses = true;
opts.reviewerSpikeWeight = 1.0;
opts.reviewerNoSpikeWeight = 1.0;

% Best model selection on reviewer-val.
opts.bestMetric = 'valloss';        % 'valloss' or 'valacc'
opts.maxAllowedValAccDrop = 0.020;
% Epoch zero is a diagnostic baseline, never a trained-model checkpoint.
opts.earlyStoppingPatience = Inf;   % completed epochs without improvement
opts.evaluateTestDuringTraining = false;
opts.evaluateHeldOutTest = true;
opts.fixedEpochTraining = false;

% Leave false if the dlnetwork already ends with softmax/probabilities.
opts.applySoftmaxToOutput = false;

% Loading reviewer train into memory speeds training. Turn off if memory is tight.
opts.loadReviewerTrainToMemory = true;

opts = merge_opts(opts, optsIn);
useValidation = ~opts.fixedEpochTraining;
opts.evaluateTestDuringTraining = opts.evaluateTestDuringTraining && ...
    opts.evaluateHeldOutTest && useValidation;
loadTestBeforeTraining = opts.evaluateHeldOutTest && useValidation;

if ~isscalar(opts.numEpochs) || ~isfinite(opts.numEpochs) || ...
        opts.numEpochs < 1 || opts.numEpochs ~= floor(opts.numEpochs)
    error('opts.numEpochs must be a positive integer.');
end
if ~isscalar(opts.earlyStoppingPatience) || ...
        isnan(opts.earlyStoppingPatience) || opts.earlyStoppingPatience < 1 || ...
        (isfinite(opts.earlyStoppingPatience) && ...
        opts.earlyStoppingPatience ~= floor(opts.earlyStoppingPatience))
    error('opts.earlyStoppingPatience must be a positive integer or Inf.');
end

if ~isscalar(opts.polarityFlipProbability) || ...
        ~isfinite(opts.polarityFlipProbability) || ...
        opts.polarityFlipProbability < 0 || opts.polarityFlipProbability > 1
    error('opts.polarityFlipProbability must be a finite scalar from 0 to 1.');
end

if opts.usePolarityAugmentation
    polarityStream = RandStream('mt19937ar', 'Seed', double(opts.polarityRngSeed));
else
    polarityStream = [];
end

augmentationInfo = struct();
augmentationInfo.name = 'global_polarity_inversion';
augmentationInfo.enabled = logical(opts.usePolarityAugmentation);
augmentationInfo.probability = double(opts.polarityFlipProbability);
augmentationInfo.rngSeed = double(opts.polarityRngSeed);
augmentationInfo.scope = 'training only; all channels and time samples; both labels';
augmentationInfo.validationAndTestAugmented = false;

useGPU = canUseGPU;
fprintf('Use GPU: %d\n', useGPU);
rng(opts.rngSeed);

if opts.usePolarityAugmentation
    fprintf('Training augmentation: global polarity inversion, p=%.2f (validation/test unchanged)\n', ...
        opts.polarityFlipProbability);
else
    fprintf('Training augmentation: none\n');
end

%% ======================== LOAD REVIEWER DATASET ==========================

if ~isfile(opts.reviewerDatasetFile)
    error('Reviewer-supervised dataset not found. Build/copy Step12a output first:\n%s', opts.reviewerDatasetFile);
end

reviewData = struct();
reviewData.mode = 'matfile';
reviewData.m = matfile(opts.reviewerDatasetFile);

yReviewerTrain = load_reviewer_labels(opts.reviewerDatasetFile, 'train');
yReviewerVal = [];
yReviewerTest = [];
if useValidation
    yReviewerVal = load_reviewer_labels(opts.reviewerDatasetFile, 'val');
end
if loadTestBeforeTraining
    yReviewerTest = load_reviewer_labels(opts.reviewerDatasetFile, 'test');
end

szTrain = size(reviewData.m, 'X_train');
C = szTrain(2);
T = szTrain(3);

fprintf('\nReviewer-supervised dataset:\n%s\n', opts.reviewerDatasetFile);
fprintf('X_train: [%s] | spike=%d | no-spike=%d\n', num2str(szTrain), sum(yReviewerTrain==1), sum(yReviewerTrain==0));
if useValidation
    fprintf('X_val:   [%s] | spike=%d | no-spike=%d\n', num2str(size(reviewData.m, 'X_val')), sum(yReviewerVal==1), sum(yReviewerVal==0));
end
if loadTestBeforeTraining
    fprintf('X_test:  [%s] | spike=%d | no-spike=%d\n', num2str(size(reviewData.m, 'X_test')), sum(yReviewerTest==1), sum(yReviewerTest==0));
end

wReviewerTrain = ones(size(yReviewerTrain));
wReviewerTrain(yReviewerTrain == 1) = opts.reviewerSpikeWeight;
wReviewerTrain(yReviewerTrain == 0) = opts.reviewerNoSpikeWeight;

if opts.loadReviewerTrainToMemory
    fprintf('Loading reviewer train split into memory...\n');
    XReviewerTrain = read_base_X(reviewData, 'X_train', (1:numel(yReviewerTrain))', C, T);
else
    XReviewerTrain = [];
end

%% ======================== BUILD FRESH MODEL ==============================

[net, architectureInfo] = build_fresh_network_from_template(opts.architectureModelFile, opts);
architectureModelFile = char(opts.architectureModelFile);

fprintf('\nFresh CNN architecture template:\n%s\n', architectureModelFile);
fprintf('Learnable parameters were reinitialized before reviewer-supervised training.\n');

%% ======================== OPTIONAL ORIGINAL REPLAY =======================

baseData = [];
yOrigTrain = [];
if opts.useReplay
    if isempty(opts.originalDatasetFile) || ~isfile(opts.originalDatasetFile)
        error('opts.useReplay=true but original dataset is missing:\n%s', opts.originalDatasetFile);
    end
    [baseData, yOrigTrain, yOrigVal, yOrigTest, Cbase, Tbase] = open_base_dataset(opts.originalDatasetFile); %#ok<ASGLU>
    if Cbase ~= C || Tbase ~= T
        error('Reviewer dataset C/T = %d/%d but original replay dataset C/T = %d/%d.', C, T, Cbase, Tbase);
    end
    fprintf('\nOriginal replay dataset:\n%s\n', opts.originalDatasetFile);
    fprintf('Replay train labels: spike=%d | no-spike=%d\n', sum(yOrigTrain==1), sum(yOrigTrain==0));
end

%% ======================== BASELINE EVALUATION ============================

[trainAcc0, trainLoss0] = evaluate_reviewer_train(net, reviewData, XReviewerTrain, yReviewerTrain, opts, C, T, useGPU);
[valAcc0, valLoss0, yPredVal0, pVal0] = deal(NaN, NaN, [], []);
if useValidation
    [valAcc0, valLoss0, yPredVal0, pVal0] = evaluateModelBase(net, reviewData, 'X_val', yReviewerVal, opts.miniBatchSize, C, T, useGPU, opts.applySoftmaxToOutput);
end
testAcc0 = NaN;
testLoss0 = NaN;
yPredTest0 = [];
pTest0 = [];
if opts.evaluateTestDuringTraining
    [testAcc0, testLoss0, yPredTest0, pTest0] = evaluateModelBase(net, reviewData, 'X_test', yReviewerTest, opts.miniBatchSize, C, T, useGPU, opts.applySoftmaxToOutput);
end

fprintf('\nBefore reviewer-supervised from-scratch training:\n');
fprintf('Train acc %.2f%% | loss %.4f\n', 100*trainAcc0, trainLoss0);
if useValidation
    fprintf('Val   acc %.2f%% | loss %.4f\n', 100*valAcc0, valLoss0);
else
    fprintf('Fixed-epoch training: %d epochs.\n', opts.numEpochs);
end
if opts.evaluateTestDuringTraining
    fprintf('Test  acc %.2f%% | loss %.4f\n', 100*testAcc0, testLoss0);
elseif opts.evaluateHeldOutTest
    fprintf('Test evaluation is deferred until the trained checkpoint is selected.\n');
end

%% ======================== FROM-SCRATCH TRAINING LOOP ======================

bestNet = [];
bestValAcc = NaN;
bestValLoss = NaN;
bestEpoch = 0;
epochsWithoutImprovement = 0;
stoppedEarly = false;

trailingAvg = [];
trailingAvgSq = [];
iteration = 0;

trainLossHistory = [];
reviewTrainAccHistory = trainAcc0;
reviewTrainLossHistory = trainLoss0;
valAccHistory = valAcc0;
valLossHistory = valLoss0;
testAccHistory = testAcc0;
testLossHistory = testLoss0;
polarityFlipCountHistory = zeros(0,1);

fprintf('\nStarting reviewer-supervised from-scratch training...\n');

for epoch = 1:opts.numEpochs
    tic;

    idxRev = make_feedback_epoch_indices(yReviewerTrain, opts.balanceReviewerTrainClasses);
    yepoch = yReviewerTrain(idxRev);
    wepoch = wReviewerTrain(idxRev);

    if opts.loadReviewerTrainToMemory
        Xepoch = XReviewerTrain(idxRev,:,:);
    else
        Xepoch = read_base_X(reviewData, 'X_train', idxRev, C, T);
    end

    if opts.useReplay
        nReplay = min(round(numel(idxRev) * opts.replayPerReviewer), opts.maxReplayPerEpoch);
        idxReplay = make_replay_indices(yOrigTrain, nReplay, opts.balanceReplayClasses);
        Xreplay = read_base_X(baseData, 'X_train', idxReplay, C, T);
        yreplay = yOrigTrain(idxReplay);
        wreplay = ones(numel(yreplay), 1);

        Xepoch = cat(1, Xepoch, Xreplay);
        yepoch = [yepoch; yreplay(:)];
        wepoch = [wepoch; wreplay];
    else
        idxReplay = [];
    end

    Nepoch = numel(yepoch);
    order = randperm(Nepoch);
    epochLoss = 0;
    nBatches = 0;
    nPolarityFlipped = 0;

    for s = 1:opts.miniBatchSize:Nepoch
        iteration = iteration + 1;
        e = min(s + opts.miniBatchSize - 1, Nepoch);
        idx = order(s:e);

        Xbatch = Xepoch(idx,:,:);
        [Xbatch, nBatchFlipped] = apply_polarity_augmentation(Xbatch, opts, polarityStream);
        nPolarityFlipped = nPolarityFlipped + nBatchFlipped;

        [dlX, dlT] = make_dlX_dlT_for_model(net, Xbatch, yepoch(idx), useGPU);
        dlW = make_dlW_for_model(wepoch(idx), useGPU);
        [loss, gradients, state] = dlfeval(@modelGradients, net, dlX, dlT, dlW, opts.applySoftmaxToOutput);
        net.State = state;

        [net, trailingAvg, trailingAvgSq] = adamupdate(net, gradients, trailingAvg, trailingAvgSq, iteration, opts.learnRate);
        epochLoss = epochLoss + double(gather(extractdata(loss)));
        nBatches = nBatches + 1;
    end

    meanTrainLoss = epochLoss / max(nBatches,1);

    [trainAcc, trainLoss] = evaluate_reviewer_train(net, reviewData, XReviewerTrain, yReviewerTrain, opts, C, T, useGPU);
    valAcc = NaN;
    valLoss = NaN;
    if useValidation
        [valAcc, valLoss] = evaluateModelBase(net, reviewData, 'X_val', yReviewerVal, opts.miniBatchSize, C, T, useGPU, opts.applySoftmaxToOutput);
    end
    testAcc = NaN;
    testLoss = NaN;
    if opts.evaluateTestDuringTraining
        [testAcc, testLoss] = evaluateModelBase(net, reviewData, 'X_test', yReviewerTest, opts.miniBatchSize, C, T, useGPU, opts.applySoftmaxToOutput);
    end

    trainLossHistory(end+1,1) = meanTrainLoss;
    reviewTrainAccHistory(end+1,1) = trainAcc;
    reviewTrainLossHistory(end+1,1) = trainLoss;
    valAccHistory(end+1,1) = valAcc;
    valLossHistory(end+1,1) = valLoss;
    testAccHistory(end+1,1) = testAcc;
    testLossHistory(end+1,1) = testLoss;
    polarityFlipCountHistory(end+1,1) = nPolarityFlipped;

    if opts.evaluateTestDuringTraining
        fprintf(['Epoch %d/%d | train %.4f | reviewer-train %.2f%%/%.4f | ' ...
             'val %.2f%%/%.4f | test %.2f%%/%.4f | replay=%d | polarity=%d/%d | %.1f sec\n'], ...
        epoch, opts.numEpochs, meanTrainLoss, 100*trainAcc, trainLoss, ...
        100*valAcc, valLoss, 100*testAcc, testLoss, numel(idxReplay), ...
        nPolarityFlipped, Nepoch, toc);
    elseif useValidation
        fprintf(['Epoch %d/%d | train %.4f | reviewer-train %.2f%%/%.4f | ' ...
            'val %.2f%%/%.4f | replay=%d | polarity=%d/%d | %.1f sec\n'], ...
            epoch, opts.numEpochs, meanTrainLoss, 100*trainAcc, trainLoss, ...
            100*valAcc, valLoss, numel(idxReplay), nPolarityFlipped, Nepoch, toc);
    else
        fprintf(['Epoch %d/%d | train %.4f | reviewer-train %.2f%%/%.4f | ' ...
            'replay=%d | polarity=%d/%d | %.1f sec\n'], ...
            epoch, opts.numEpochs, meanTrainLoss, 100*trainAcc, trainLoss, ...
            numel(idxReplay), nPolarityFlipped, Nepoch, toc);
    end

    if ~useValidation, continue; end
    if is_better_model(valAcc, valLoss, bestValAcc, bestValLoss, opts)
        bestValAcc = valAcc;
        bestValLoss = valLoss;
        bestNet = net;
        bestEpoch = epoch;
        epochsWithoutImprovement = 0;
        fprintf('*** New best reviewer-trained model at epoch %d: val acc %.2f%% | val loss %.4f ***\n', ...
            epoch, 100*valAcc, valLoss);
    else
        epochsWithoutImprovement = epochsWithoutImprovement + 1;
    end
    if epochsWithoutImprovement >= opts.earlyStoppingPatience
        stoppedEarly = true;
        fprintf('Early stopping after %d epochs without validation improvement.\n', ...
            epochsWithoutImprovement);
        break;
    end
end

%% ======================== FINAL EVALUATION ===============================

if opts.fixedEpochTraining
    bestNet = net;
    bestEpoch = epoch;
end
if bestEpoch < 1 || isempty(bestNet)
    error('Step12e:NoTrainedCheckpoint', ...
        ['No trained epoch had finite validation metrics. ', ...
        'No model has been saved; inspect the training data and losses.']);
end
checkpointInfo = struct();
checkpointInfo.version = 'trained_epochs_only_v1';
checkpointInfo.selectionMetric = opts.bestMetric;
if opts.fixedEpochTraining
    checkpointInfo.selectionMetric = 'fixed_epoch_count';
end
checkpointInfo.initialEpochEligible = false;
checkpointInfo.bestEpoch = bestEpoch;
checkpointInfo.completedEpochs = epoch;
checkpointInfo.stoppedEarly = stoppedEarly;
checkpointInfo.earlyStoppingPatience = opts.earlyStoppingPatience;
checkpointInfo.initialValidationLoss = valLoss0;
checkpointInfo.selectedValidationLoss = bestValLoss;
checkpointInfo.improvesInitialValidationLoss = bestValLoss < valLoss0;
checkpointInfo.testEvaluatedDuringTraining = logical(opts.evaluateTestDuringTraining);
checkpointInfo.testEvaluatedAfterTraining = logical(opts.evaluateHeldOutTest);
if useValidation && ~checkpointInfo.improvesInitialValidationLoss
    warning('Step12e:NoImprovementOverInitialization', ...
        ['The selected trained checkpoint has validation loss %.4f, ', ...
        'versus %.4f at initialization. Training has not improved ', ...
        'validation log loss over that baseline.'],bestValLoss,valLoss0);
end

netFinal = net;
net = bestNet;

[trainAcc, trainLoss, yPredTrain, pTrain] = evaluate_reviewer_train(net, reviewData, XReviewerTrain, yReviewerTrain, opts, C, T, useGPU);
[valAcc, valLoss, yPredVal, pVal] = deal(NaN, NaN, [], []);
[testAcc, testLoss, yPredTest, pTest] = deal(NaN, NaN, [], []);
if useValidation
    [valAcc, valLoss, yPredVal, pVal] = evaluateModelBase(net, reviewData, 'X_val', yReviewerVal, opts.miniBatchSize, C, T, useGPU, opts.applySoftmaxToOutput);
end
if opts.evaluateHeldOutTest
    if ~loadTestBeforeTraining
        yReviewerTest = load_reviewer_labels(opts.reviewerDatasetFile, 'test');
        fprintf('X_test:  [%s] | spike=%d | no-spike=%d\n', num2str(size(reviewData.m, 'X_test')), sum(yReviewerTest==1), sum(yReviewerTest==0));
    end
    [testAcc, testLoss, yPredTest, pTest] = evaluateModelBase(net, reviewData, 'X_test', yReviewerTest, opts.miniBatchSize, C, T, useGPU, opts.applySoftmaxToOutput);
end

fprintf('\nBest reviewer-trained epoch: %d\n', bestEpoch);
fprintf('Train acc %.2f%% | loss %.4f\n', 100*trainAcc, trainLoss);
if useValidation
    fprintf('Val   acc %.2f%% | loss %.4f\n', 100*valAcc, valLoss);
end
if opts.evaluateHeldOutTest
    fprintf('Test  acc %.2f%% | loss %.4f\n', 100*testAcc, testLoss);
end

%% ======================== SAVE UPDATED MODEL =============================

outDir = fileparts(opts.outModel);
if ~isempty(outDir) && ~exist(outDir, 'dir')
    mkdir(outDir);
end

save(opts.outModel, ...
    'bestNet','netFinal','bestEpoch','opts','architectureModelFile','architectureInfo','augmentationInfo','checkpointInfo', ...
    'trainAcc0','trainLoss0','valAcc0','valLoss0','testAcc0','testLoss0', ...
    'trainAcc','trainLoss','valAcc','valLoss','testAcc','testLoss', ...
    'yPredTrain','yPredVal','yPredTest','pTrain','pVal','pTest', ...
    'yPredVal0','yPredTest0','pVal0','pTest0', ...
    'trainLossHistory','reviewTrainAccHistory','reviewTrainLossHistory', ...
    'valAccHistory','valLossHistory','testAccHistory','testLossHistory','polarityFlipCountHistory', ...
    '-v7.3');

fprintf('\nSaved reviewer-supervised from-scratch model:\n%s\n', opts.outModel);

results = struct();
results.outModel = opts.outModel;
results.bestEpoch = bestEpoch;
results.checkpointInfo = checkpointInfo;
results.reviewerDatasetFile = opts.reviewerDatasetFile;
results.modelFile = '';
results.architectureModelFile = opts.architectureModelFile;
results.originalDatasetFile = opts.originalDatasetFile;
results.trainAcc0 = trainAcc0;
results.trainLoss0 = trainLoss0;
results.valAcc0 = valAcc0;
results.valLoss0 = valLoss0;
results.testAcc0 = testAcc0;
results.testLoss0 = testLoss0;
results.trainAcc = trainAcc;
results.trainLoss = trainLoss;
results.valAcc = valAcc;
results.valLoss = valLoss;
results.testAcc = testAcc;
results.testLoss = testLoss;
results.augmentationInfo = augmentationInfo;
results.polarityFlipCountHistory = polarityFlipCountHistory;
results.opts = opts;

end

function labels = load_reviewer_labels(datasetFile, split)
name = ['y_' split];
data = load(datasetFile, name);
assert(isfield(data, name) && ~isempty(data.(name)), 'Step12e:EmptyReviewerSplit', ...
    'Reviewer dataset needs nonempty %s labels.', split);
labels = double(data.(name));
labels = labels(:);
end

function [acc, meanLoss, yPred, pSpike] = evaluate_reviewer_train(net, reviewData, XReviewerTrain, yReviewerTrain, opts, C, T, useGPU)
if opts.loadReviewerTrainToMemory
    [acc, meanLoss, yPred, pSpike] = evaluateModelArray(net, XReviewerTrain, yReviewerTrain, opts.miniBatchSize, useGPU, opts.applySoftmaxToOutput);
else
    [acc, meanLoss, yPred, pSpike] = evaluateModelBase(net, reviewData, 'X_train', yReviewerTrain, opts.miniBatchSize, C, T, useGPU, opts.applySoftmaxToOutput);
end
end

function opts = merge_opts(opts, optsIn)
if nargin < 2 || isempty(optsIn)
    return;
end
f = fieldnames(optsIn);
for ii = 1:numel(f)
    opts.(f{ii}) = optsIn.(f{ii});
end
end

function [net, architectureInfo] = build_fresh_network_from_template(templateFile, opts)

    if isempty(templateFile) || ~isfile(templateFile)
        error('Architecture template model not found:\n%s', templateFile);
    end

    M = load(templateFile);
    if isfield(M, 'bestNet')
        templateNet = M.bestNet;
        templateField = 'bestNet';
    elseif isfield(M, 'netFinal')
        templateNet = M.netFinal;
        templateField = 'netFinal';
    elseif isfield(M, 'net')
        templateNet = M.net;
        templateField = 'net';
    else
        error('Template model does not contain bestNet/netFinal/net: %s', templateFile);
    end

    if ~isa(templateNet, 'dlnetwork')
        error('Expected a dlnetwork architecture template. Loaded class is %s.', class(templateNet));
    end

    net = templateNet;
    net = reset_network_state(net);
    net = reset_network_learnables(net);

    architectureInfo = struct();
    architectureInfo.templateFile = char(templateFile);
    architectureInfo.templateField = templateField;
    architectureInfo.initialization = 'fresh He normal for weights; zero bias/offset; unit scale; reset state';
    architectureInfo.rngSeed = opts.rngSeed;
    architectureInfo.created = datestr(now);
end

function net = reset_network_learnables(net)

    L = net.Learnables;
    if isempty(L)
        warning('Template network has no learnable parameters to reset.');
        return;
    end

    if ~ismember('Value', L.Properties.VariableNames)
        error('Unexpected dlnetwork Learnables table: missing Value column.');
    end

    newValues = L.Value;
    for ii = 1:height(L)
        paramName = "";
        if ismember('Parameter', L.Properties.VariableNames)
            paramName = lower(string(L.Parameter(ii)));
        end
        newValues{ii} = initialize_parameter_like(L.Value{ii}, paramName);
    end

    L.Value = newValues;
    try
        net.Learnables = L;
    catch ME
        warning('Could not assign named reinitialized learnables (%s). Trying generic dlupdate reset.', ME.message);
        net = dlupdate(@generic_random_parameter, net);
    end
end

function y = initialize_parameter_like(x, paramName)

    data = extractdata(x);
    sz = size(data);

    if contains(paramName, 'bias') || contains(paramName, 'offset')
        vals = zeros_like_data(data, sz);
    elseif contains(paramName, 'scale')
        vals = ones_like_data(data, sz);
    else
        vals = he_random_like_data(data, sz);
    end

    if isa(x, 'dlarray')
        y = dlarray(vals);
    else
        y = vals;
    end
end

function y = generic_random_parameter(x)

    data = extractdata(x);
    vals = he_random_like_data(data, size(data));
    if isa(x, 'dlarray')
        y = dlarray(vals);
    else
        y = vals;
    end
end

function vals = he_random_like_data(data, sz)

    fanIn = estimate_fan_in(sz);
    scale = sqrt(2 / max(fanIn, 1));
    vals = randn_numeric_like(data, sz) .* scale;
end

function fanIn = estimate_fan_in(sz)

    sz = double(sz);
    if isempty(sz)
        fanIn = 1;
    elseif numel(sz) == 1
        fanIn = sz(1);
    elseif numel(sz) == 2
        fanIn = sz(2);
    else
        fanIn = prod(sz(1:end-1));
    end
end

function vals = zeros_like_data(data, sz)

    vals = zeros(sz, numeric_class_like(data));
    if isa(data, 'gpuArray')
        vals = gpuArray(vals);
    end
end

function vals = ones_like_data(data, sz)

    vals = ones(sz, numeric_class_like(data));
    if isa(data, 'gpuArray')
        vals = gpuArray(vals);
    end
end

function vals = randn_numeric_like(data, sz)

    vals = randn(sz, numeric_class_like(data));
    if isa(data, 'gpuArray')
        vals = gpuArray(vals);
    end
end

function cls = numeric_class_like(data)

    if isa(data, 'gpuArray')
        cls = classUnderlying(data);
    else
        cls = class(data);
    end
    if strcmp(cls, 'logical') || strcmp(cls, 'char')
        cls = 'single';
    end
end

function net = reset_network_state(net)

    S = net.State;
    if isempty(S) || ~ismember('Value', S.Properties.VariableNames)
        return;
    end

    newValues = S.Value;
    for ii = 1:height(S)
        stateName = "";
        if ismember('Parameter', S.Properties.VariableNames)
            stateName = lower(string(S.Parameter(ii)));
        end
        data = extractdata(S.Value{ii});
        if contains(stateName, 'variance')
            vals = ones_like_data(data, size(data));
        else
            vals = zeros_like_data(data, size(data));
        end
        if isa(S.Value{ii}, 'dlarray')
            newValues{ii} = dlarray(vals);
        else
            newValues{ii} = vals;
        end
    end

    S.Value = newValues;
    try
        net.State = S;
    catch ME
        warning('Could not reset dlnetwork state: %s', ME.message);
    end
end
function [baseData, y_train, y_val, y_test, C, T] = open_base_dataset(datasetFile)

    info = whos('-file', datasetFile);
    names = {info.name};

    if all(ismember({'X_train','X_val','X_test','y_train','y_val','y_test'}, names))
        baseData.mode = 'matfile';
        baseData.m = matfile(datasetFile);

        sz = size(baseData.m, 'X_train');
        C = sz(2);
        T = sz(3);

        S = load(datasetFile, 'y_train','y_val','y_test');
        y_train = double(S.y_train(:));
        y_val = double(S.y_val(:));
        y_test = double(S.y_test(:));

    elseif ismember('dataset', names)
        S = load(datasetFile, 'dataset');
        baseData.mode = 'struct';
        baseData.dataset = S.dataset;

        sz = size(S.dataset.X_train);
        C = sz(2);
        T = sz(3);

        y_train = double(S.dataset.y_train(:));
        y_val = double(S.dataset.y_val(:));
        y_test = double(S.dataset.y_test(:));

    else
        error('Unknown dataset format: %s', datasetFile);
    end
end

function idx = make_feedback_epoch_indices(y, doBalance)

    y = double(y(:));

    if ~doBalance || numel(unique(y)) < 2
        idx = (1:numel(y))';
        return;
    end

    idx0 = find(y == 0);
    idx1 = find(y == 1);
    n = max(numel(idx0), numel(idx1));

    idx0 = idx0(randi(numel(idx0), n, 1));
    idx1 = idx1(randi(numel(idx1), n, 1));

    idx = [idx0; idx1];
end

function idx = make_replay_indices(y_train, nReplay, doBalance)

    y_train = double(y_train(:));

    if nReplay <= 0
        idx = [];
        return;
    end

    if ~doBalance || numel(unique(y_train)) < 2
        idx = randi(numel(y_train), nReplay, 1);
        return;
    end

    n0 = floor(nReplay/2);
    n1 = nReplay - n0;

    idx0all = find(y_train == 0);
    idx1all = find(y_train == 1);

    idx0 = idx0all(randi(numel(idx0all), n0, 1));
    idx1 = idx1all(randi(numel(idx1all), n1, 1));

    idx = [idx0; idx1];
end

function [X, nFlipped] = apply_polarity_augmentation(X, opts, stream)

    nFlipped = 0;
    if ~opts.usePolarityAugmentation || opts.polarityFlipProbability <= 0 || isempty(X)
        return;
    end

    if isempty(stream)
        flipMask = rand(size(X,1), 1) < opts.polarityFlipProbability;
    else
        flipMask = rand(stream, size(X,1), 1) < opts.polarityFlipProbability;
    end

    if any(flipMask)
        X(flipMask,:,:) = -X(flipMask,:,:);
        nFlipped = nnz(flipMask);
    end
end

function [dlX, dlT] = make_dlX_dlT_for_model(net, X, y, useGPU)

    inputLayer = net.Layers(1);
    inputClass = class(inputLayer);

    B = size(X,1);

    if contains(inputClass, 'ImageInputLayer')
        X = reshape(single(X), [B size(X,2) size(X,3) 1]);
        X = permute(X, [2 3 4 1]);      % C x T x 1 x B
        dlX = dlarray(X, 'SSCB');

    elseif contains(inputClass, 'SequenceInputLayer')
        X = permute(single(X), [2 3 1]); % C x T x B
        dlX = dlarray(X, 'CTB');

    else
        error('Unsupported input layer type: %s', inputClass);
    end

    Tmat = zeros(2, B, 'single');
    Tmat(1, y == 0) = 1;
    Tmat(2, y == 1) = 1;

    dlT = dlarray(Tmat, 'CB');

    if useGPU
        dlX = gpuArray(dlX);
        dlT = gpuArray(dlT);
    end
end

function dlW = make_dlW_for_model(w, useGPU)

    w = single(w(:))';
    w(~isfinite(w) | w <= 0) = 1;
    dlW = dlarray(w, 'CB');

    if useGPU
        dlW = gpuArray(dlW);
    end
end

function [loss, gradients, state] = modelGradients(net, dlX, dlT, dlW, applySoftmaxToOutput)

    [dlY, state] = forward(net, dlX);

    if applySoftmaxToOutput
        dlY = softmax(dlY);
    end

    epsVal = 1e-7;
    perObsLoss = -sum(dlT .* log(dlY + epsVal), 1);
    loss = sum(dlW .* perObsLoss) ./ max(sum(dlW), epsVal);

    gradients = dlgradient(loss, net.Learnables);
end

function [acc, meanLoss, yPredAll, pSpikeAll] = evaluateModelArray(net, Xall, y, miniBatchSize, useGPU, applySoftmaxToOutput)

    N = numel(y);

    yPredAll = zeros(N,1);
    pSpikeAll = zeros(N,1);

    lossSum = 0;
    nBatches = 0;

    for s = 1:miniBatchSize:N

        e = min(s + miniBatchSize - 1, N);
        idx = s:e;

        [dlX, dlT] = make_dlX_dlT_for_model(net, Xall(idx,:,:), y(idx), useGPU);

        dlY = predict(net, dlX);

        if applySoftmaxToOutput
            dlY = softmax(dlY);
        end

        epsVal = 1e-7;
        loss = -mean(sum(dlT .* log(dlY + epsVal), 1));

        P = gather(extractdata(dlY));

        [~, pc] = max(P, [], 1);
        yPred = pc(:) - 1;

        yPredAll(idx) = yPred;
        pSpikeAll(idx) = P(2,:)';

        lossSum = lossSum + double(gather(extractdata(loss)));
        nBatches = nBatches + 1;
    end

    acc = mean(yPredAll == y);
    meanLoss = lossSum / max(nBatches,1);
end

function [acc, meanLoss, yPredAll, pSpikeAll] = evaluateModelBase(net, baseData, xVar, y, miniBatchSize, C, T, useGPU, applySoftmaxToOutput)

    N = numel(y);

    yPredAll = zeros(N,1);
    pSpikeAll = zeros(N,1);

    lossSum = 0;
    nBatches = 0;

    for s = 1:miniBatchSize:N

        e = min(s + miniBatchSize - 1, N);
        idx = s:e;

        X = read_base_X(baseData, xVar, idx, C, T);

        [dlX, dlT] = make_dlX_dlT_for_model(net, X, y(idx), useGPU);

        dlY = predict(net, dlX);

        if applySoftmaxToOutput
            dlY = softmax(dlY);
        end

        epsVal = 1e-7;
        loss = -mean(sum(dlT .* log(dlY + epsVal), 1));

        P = gather(extractdata(dlY));

        [~, pc] = max(P, [], 1);
        yPred = pc(:) - 1;

        yPredAll(idx) = yPred;
        pSpikeAll(idx) = P(2,:)';

        lossSum = lossSum + double(gather(extractdata(loss)));
        nBatches = nBatches + 1;
    end

    acc = mean(yPredAll == y);
    meanLoss = lossSum / max(nBatches,1);
end

function tf = is_better_model(valAcc, valLoss, bestValAcc, bestValLoss, opts)

    if ~isfinite(valAcc) || ~isfinite(valLoss)
        tf = false;
        return;
    end

    if isnan(bestValAcc) || isnan(bestValLoss)
        tf = true;
        return;
    end

    maxAccDrop = 0;
    if isfield(opts, 'maxAllowedValAccDrop') && ~isempty(opts.maxAllowedValAccDrop)
        maxAccDrop = opts.maxAllowedValAccDrop;
    end

    switch lower(opts.bestMetric)
        case 'valacc'
            tf = valAcc > bestValAcc || ...
                (abs(valAcc - bestValAcc) < 1e-12 && valLoss < bestValLoss);
        case 'valloss'
            accGuardOk = valAcc >= bestValAcc - maxAccDrop;
            tf = accGuardOk && (valLoss < bestValLoss || ...
                (abs(valLoss - bestValLoss) < 1e-12 && valAcc > bestValAcc));
        otherwise
            error('Unknown opts.bestMetric: %s', opts.bestMetric);
    end
end

function X = read_base_X(baseData, xVar, idx, C, T)

    idx = idx(:);

    switch baseData.mode

        case 'matfile'
            [idxRead, orderRead] = sort(idx);
            [~, undoRead] = sort(orderRead);
            X = read_matfile_rows(baseData.m, xVar, idxRead, C, T);
            X = X(undoRead,:,:);

        case 'struct'
            switch xVar
                case 'X_train'
                    X = baseData.dataset.X_train(idx,:,:);
                case 'X_val'
                    X = baseData.dataset.X_val(idx,:,:);
                case 'X_test'
                    X = baseData.dataset.X_test(idx,:,:);
                otherwise
                    error('Unsupported xVar: %s', xVar);
            end

            if ndims(X) == 2
                X = reshape(X, [1 C T]);
            else
                X = reshape(X, [numel(idx) C T]);
            end

        otherwise
            error('Unknown baseData.mode: %s', baseData.mode);
    end

    X = single(X);
end

function X = read_matfile_rows(m, xVar, idxRead, C, T)

    idxRead = idxRead(:)';
    N = numel(idxRead);

    if N == 0
        X = zeros(0, C, T, 'single');
        return;
    end

    d = diff(idxRead);
    canReadAsRange = N == 1 || all(d == d(1));

    if canReadAsRange
        if N == 1
            rowIdx = idxRead(1);
        else
            rowIdx = idxRead(1):d(1):idxRead(end);
        end

        switch xVar
            case 'X_train'
                X = m.X_train(rowIdx,:,:);
            case 'X_val'
                X = m.X_val(rowIdx,:,:);
            case 'X_test'
                X = m.X_test(rowIdx,:,:);
            otherwise
                error('Unsupported xVar: %s', xVar);
        end

        if ndims(X) == 2
            X = reshape(X, [1 C T]);
        else
            X = reshape(X, [N C T]);
        end
        X = single(X);
        return;
    end

    X = zeros(N, C, T, 'single');
    for ii = 1:N
        switch xVar
            case 'X_train'
                oneX = m.X_train(idxRead(ii),:,:);
            case 'X_val'
                oneX = m.X_val(idxRead(ii),:,:);
            case 'X_test'
                oneX = m.X_test(idxRead(ii),:,:);
            otherwise
                error('Unsupported xVar: %s', xVar);
        end
        X(ii,:,:) = reshape(single(oneX), [1 C T]);
    end
end
function print_template_feedback_summary(TfbAudit, yfb)

if ~istable(TfbAudit) || height(TfbAudit) ~= numel(yfb)
    return;
end

if ismember('templateSuggestion', TfbAudit.Properties.VariableNames)
    tmplSug = string(TfbAudit.templateSuggestion);
    fprintf('Template suggestions: spike-like=%d | uncertain=%d | weak-match=%d\n', ...
        sum(tmplSug == "spike-like"), sum(tmplSug == "uncertain"), sum(tmplSug == "weak-match"));
end

if ismember('spikeWaveCorr', TfbAudit.Properties.VariableNames)
    tpl = TfbAudit.spikeWaveCorr;
    fprintf('Template corr mean: all=%.3f | spike=%.3f | no-spike=%.3f\n', ...
        mean(tpl, 'omitnan'), mean(tpl(yfb == 1), 'omitnan'), mean(tpl(yfb == 0), 'omitnan'));
end
end
