function results = Step13c_FineTune_ManojPlusClinical_CNN(optsIn)
%% ------------------------------------------------------------------------
% Step13c_FineTune_ManojPlusClinical_CNN.m
%
% Fine-tune the selected, already-trained Manoj network on the augmented
% dataset built by Step13b. Original Manoj validation/test splits are used.
%
% The trained baseline remains eligible. Fine-tuning epoch zero explicitly
% means the original trained Manoj checkpoint was retained, not random weights.
% Step13i enables initializeFromScratch: newly initialized weights/state,
% with random epoch zero excluded from checkpoint selection.
% -------------------------------------------------------------------------

clc;
if nargin < 1 || isempty(optsIn)
    optsIn = struct();
end

%% ======================== USER SETTINGS =================================

opts.reviewerDatasetFile = '/data/MEG/Research/SpikeDetection/DL_model/dataset_DL_ready_ManojPlusClinical_win_m250_p500_bp5_50.mat';

opts.modelFile = '/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500/Step12e_model_reviewer_hardnegative_ManojOnly_fromscratch.mat';
opts.originalDatasetFile = '/data/MEG/Research/SpikeDetection/DL_model/dataset_DL_ready_candidateRejected_ManojOnly_win_m250_p500_bp5_50.mat';
opts.outModel = '/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500/Step13c_model_ManojPlusClinical_finetuned_SpikeScoutBundle.mat';

opts.numEpochs = 15;
opts.miniBatchSize = 32;
opts.learnRate = 1e-5;
opts.rngSeed = 20261028;
opts.initializeFromScratch = false; % new launcher Step13i enables fresh training

% Training-only augmentation. A single sign is applied to every channel and
% time sample in a selected epoch; validation and test data are unchanged.
opts.usePolarityAugmentation = false;
opts.polarityFlipProbability = 0.50;
opts.polarityRngSeed = 20260819;

% Original Manoj examples are already included in the augmented train split.
opts.useReplay = false;
opts.replayPerReviewer = 0;
opts.maxReplayPerEpoch = 0;
opts.balanceReplayClasses = true;

% Reviewer train split is usually close to balanced if Step12a used 1:1 background.
opts.balanceReviewerTrainClasses = true;
opts.reviewerSpikeWeight = 1.0;
opts.reviewerNoSpikeWeight = 1.0;
% Optional exact source/patient batches, validated before training starts.
opts.batchPlanFile = ''; % source_patient_batch_plan_v1

% Best model selection on reviewer-val.
opts.bestMetric = 'valloss';        % 'valloss' or 'valacc'
opts.maxAllowedValAccDrop = Inf;
% Epoch zero is an ALREADY TRAINED Manoj checkpoint, eligible for retention.
opts.earlyStoppingPatience = 5;     % completed epochs without improvement
opts.evaluateTestDuringTraining = false;

% Leave false if the dlnetwork already ends with softmax/probabilities.
opts.applySoftmaxToOutput = false;

% Loading reviewer train into memory speeds training. Turn off if memory is tight.
opts.loadReviewerTrainToMemory = true;

opts = merge_opts(opts, optsIn);
assert(isscalar(opts.initializeFromScratch) && ismember(opts.initializeFromScratch,[0 1]), ...
    'initializeFromScratch must be true or false.');
assert(~isfile(opts.outModel),'Output model exists; choose a fresh opts.outModel:\n%s',opts.outModel);
assert(~opts.useReplay,'Use the augmented dataset directly; separate replay is disabled.');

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

Srev = load(opts.reviewerDatasetFile, 'y_train','y_val','y_test', ...
    'subject_id_train','subject_id_val','subject_id_test', ...
    'base_train','base_val','base_test', 'mu', 'sig', 'Tsummary', ...
    'chanLabels','FsModel','buildInfo','training_source');
assert(isfield(Srev,'buildInfo') && Srev.buildInfo.nClinicalTrain>0 && ...
    Srev.buildInfo.clinicalQCConfirmed,'Expected the QC-confirmed Step13b clinical dataset.');

yReviewerTrain = double(Srev.y_train(:));
yReviewerVal   = double(Srev.y_val(:));
yReviewerTest  = double(Srev.y_test(:));

if isempty(yReviewerTrain) || isempty(yReviewerVal) || isempty(yReviewerTest)
    error('Reviewer dataset must have non-empty train/val/test splits.');
end

szTrain = size(reviewData.m, 'X_train');
C = szTrain(2);
T = szTrain(3);

fprintf('\nReviewer-supervised dataset:\n%s\n', opts.reviewerDatasetFile);
fprintf('X_train: [%s] | spike=%d | no-spike=%d\n', num2str(szTrain), sum(yReviewerTrain==1), sum(yReviewerTrain==0));
fprintf('X_val:   [%s] | spike=%d | no-spike=%d\n', num2str(size(reviewData.m, 'X_val')), sum(yReviewerVal==1), sum(yReviewerVal==0));
fprintf('X_test:  [%s] | spike=%d | no-spike=%d\n', num2str(size(reviewData.m, 'X_test')), sum(yReviewerTest==1), sum(yReviewerTest==0));

useBatchPlan = ~isempty(opts.batchPlanFile);
samplingInfo = struct('mode','class_balanced_resampling','batchCompositionFixed',false);
if useBatchPlan
    assert(isfield(Srev,'training_source'),'Dataset lacks training_source.');
    assert(opts.reviewerSpikeWeight==1 && opts.reviewerNoSpikeWeight==1, ...
        'Use unit loss weights with the exact 16/8/8 batch plan.');
    samplingInfo = Step13g_Validate_SourcePatient_BatchPlan(opts.batchPlanFile, ...
        yReviewerTrain,Srev.training_source,Srev.subject_id_train, ...
        opts.reviewerDatasetFile,opts.numEpochs,opts.miniBatchSize);
    samplingInfo.batchCompositionFixed = true;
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

%% ======================== LOAD TRAINED MANOJ BASELINE ====================

M = load(opts.modelFile,'bestNet','bestEpoch','opts');
assert(isfield(M,'bestNet') && isa(M.bestNet,'dlnetwork') && ...
    isfield(M,'bestEpoch') && isscalar(M.bestEpoch) && ...
    isfinite(M.bestEpoch) && M.bestEpoch>=1, ...
    'Initial model must contain a trained bestNet with bestEpoch >= 1.');
initialModelBestEpoch = M.bestEpoch;
assert(isfield(M,'opts') && isfield(M.opts,'reviewerDatasetFile'), ...
    'Initial model lacks its training-dataset provenance.');
[~,expectedDatasetName,expectedDatasetExt] = fileparts(char(M.opts.reviewerDatasetFile));
[~,providedDatasetName,providedDatasetExt] = fileparts(char(opts.originalDatasetFile));
assert(strcmp([expectedDatasetName expectedDatasetExt],[providedDatasetName providedDatasetExt]), ...
    'Initial checkpoint was trained using a different source dataset.');
original = load(opts.originalDatasetFile,'mu','sig','y_val','y_test', ...
    'subject_id_val','subject_id_test','base_val','base_test');
assert(isequal(single(original.mu(:)),single(Srev.mu(:))) && ...
    isequal(single(original.sig(:)),single(Srev.sig(:))), ...
    'Original and augmented normalization differ.');
for key = {'y_val','y_test','subject_id_val','subject_id_test','base_val','base_test'}
    field = key{1};
    assert(isequal(string(original.(field)(:)),string(Srev.(field)(:))), ...
        'Original and augmented evaluation metadata differ: %s',field);
end
assert(numel(Srev.chanLabels)==C,'Missing training channel labels.');
architectureModelFile = char(opts.modelFile);
if opts.initializeFromScratch
    rng(opts.rngSeed);
    [net,architectureInfo] = build_fresh_network_from_template(opts.modelFile,opts);
    architectureInfo.templateSavedEpoch = M.bestEpoch;
    initialModelBestEpoch = 0; % no learned weights retained
    fprintf('\nFresh training: architecture copied; ALL learnable parameters reinitialized.\n');
    fprintf('Architecture source (weights discarded):\n%s\n',opts.modelFile);
else
    net = M.bestNet;
    architectureInfo = struct('initialization','pretrained Manoj bestNet, weights retained', ...
        'initialModelFile',opts.modelFile,'initialModelBestEpoch',initialModelBestEpoch);
    fprintf('\nStarting from trained Manoj epoch %d:\n%s\n',initialModelBestEpoch,opts.modelFile);
end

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
[valAcc0, valLoss0, yPredVal0, pVal0] = evaluateModelBase(net, reviewData, 'X_val', yReviewerVal, opts.miniBatchSize, C, T, useGPU, opts.applySoftmaxToOutput);
assert(isfinite(valAcc0) && isfinite(valLoss0),'The initial network has invalid validation metrics.');
testAcc0 = NaN;
testLoss0 = NaN;
yPredTest0 = [];
pTest0 = [];
if opts.evaluateTestDuringTraining
    [testAcc0, testLoss0, yPredTest0, pTest0] = evaluateModelBase(net, reviewData, 'X_test', yReviewerTest, opts.miniBatchSize, C, T, useGPU, opts.applySoftmaxToOutput);
end

if opts.initializeFromScratch
    fprintf('\nRandom initialization before fresh training (not eligible for selection):\n');
else
    fprintf('\nTrained Manoj baseline before clinical fine-tuning:\n');
end
fprintf('Train acc %.2f%% | loss %.4f\n', 100*trainAcc0, trainLoss0);
fprintf('Val   acc %.2f%% | loss %.4f\n', 100*valAcc0, valLoss0);
if opts.evaluateTestDuringTraining
    fprintf('Test  acc %.2f%% | loss %.4f\n', 100*testAcc0, testLoss0);
else
    fprintf('Test evaluation is deferred until the trained checkpoint is selected.\n');
end

%% ======================== CLINICAL FINE-TUNING LOOP =======================

if opts.initializeFromScratch
    bestNet = [];
    bestValAcc = -Inf;
    bestValLoss = Inf;
else
    bestNet = net;
    bestValAcc = valAcc0;
    bestValLoss = valLoss0;
end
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

if opts.initializeFromScratch
    fprintf('\nStarting fresh combined-data training; only trained epochs are eligible.\n');
else
    fprintf('\nStarting clinical fine-tuning; the trained Manoj baseline remains eligible.\n');
end

for epoch = 1:opts.numEpochs
    tic;

    if useBatchPlan
        idxRev = double(reshape(samplingInfo.batchRows(:,:,epoch),[],1));
    else
        idxRev = make_feedback_epoch_indices(yReviewerTrain, opts.balanceReviewerTrainClasses);
    end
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
    if useBatchPlan
        order = 1:Nepoch; % preserve exact 16/8/8 blocks; plan shuffles within each batch
        fprintf('Epoch %d unique inputs: rejected %d/%d | Manoj spikes %d/%d | clinical spikes %d/%d.\n', ...
            epoch,samplingInfo.uniqueCoverage(epoch,1),samplingInfo.groupAvailable(1), ...
            samplingInfo.uniqueCoverage(epoch,2),samplingInfo.groupAvailable(2), ...
            samplingInfo.uniqueCoverage(epoch,3),samplingInfo.groupAvailable(3));
    else
        order = randperm(Nepoch);
    end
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
    [valAcc, valLoss] = evaluateModelBase(net, reviewData, 'X_val', yReviewerVal, opts.miniBatchSize, C, T, useGPU, opts.applySoftmaxToOutput);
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
    else
        fprintf(['Epoch %d/%d | train %.4f | reviewer-train %.2f%%/%.4f | ' ...
            'val %.2f%%/%.4f | replay=%d | polarity=%d/%d | %.1f sec\n'], ...
            epoch, opts.numEpochs, meanTrainLoss, 100*trainAcc, trainLoss, ...
            100*valAcc, valLoss, numel(idxReplay), nPolarityFlipped, Nepoch, toc);
    end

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

assert(~isempty(bestNet),'No valid trained checkpoint is available.');
if opts.initializeFromScratch
    assert(bestEpoch>=1,'Random initialization must never be selected as a trained model.');
end
checkpointInfo = struct();
if opts.initializeFromScratch
    checkpointInfo.version = 'clinical_fromscratch_trained_epochs_only_v1';
else
    checkpointInfo.version = 'clinical_finetune_pretrained_baseline_v1';
end
checkpointInfo.selectionMetric = opts.bestMetric;
checkpointInfo.initialEpochEligible = ~logical(opts.initializeFromScratch);
checkpointInfo.baselineIsTrained = ~logical(opts.initializeFromScratch);
checkpointInfo.initializeFromScratch = logical(opts.initializeFromScratch);
checkpointInfo.initialModelBestEpoch = initialModelBestEpoch;
checkpointInfo.initialModelFile = opts.modelFile;
checkpointInfo.bestEpoch = bestEpoch;
checkpointInfo.completedEpochs = epoch;
checkpointInfo.stoppedEarly = stoppedEarly;
checkpointInfo.earlyStoppingPatience = opts.earlyStoppingPatience;
checkpointInfo.initialValidationLoss = valLoss0;
checkpointInfo.selectedValidationLoss = bestValLoss;
checkpointInfo.improvesInitialValidationLoss = bestValLoss < valLoss0;
checkpointInfo.testEvaluatedDuringTraining = logical(opts.evaluateTestDuringTraining);
samplingInfo.completedEpochs = epoch;
if bestEpoch==0
    fprintf(['\nFine-tuning did not improve validation loss. Retaining the ', ...
        'original trained Manoj epoch-%d checkpoint.\n'],initialModelBestEpoch);
end

netFinal = net;
net = bestNet;

[trainAcc, trainLoss, yPredTrain, pTrain] = evaluate_reviewer_train(net, reviewData, XReviewerTrain, yReviewerTrain, opts, C, T, useGPU);
[valAcc, valLoss, yPredVal, pVal] = evaluateModelBase(net, reviewData, 'X_val', yReviewerVal, opts.miniBatchSize, C, T, useGPU, opts.applySoftmaxToOutput);
[testAcc, testLoss, yPredTest, pTest] = evaluateModelBase(net, reviewData, 'X_test', yReviewerTest, opts.miniBatchSize, C, T, useGPU, opts.applySoftmaxToOutput);

if opts.initializeFromScratch
    fprintf('\nSelected fresh-training epoch: %d\n',bestEpoch);
else
    fprintf('\nSelected fine-tuning epoch: %d (zero means trained Manoj baseline retained)\n',bestEpoch);
end
fprintf('Train acc %.2f%% | loss %.4f\n', 100*trainAcc, trainLoss);
fprintf('Val   acc %.2f%% | loss %.4f\n', 100*valAcc, valLoss);
fprintf('Test  acc %.2f%% | loss %.4f\n', 100*testAcc, testLoss);

%% ======================== SAVE UPDATED MODEL =============================

% Embed deployment metadata now so the saved model can open in SpikeScout
% without requiring the training dataset on the deployment computer.
mu = single(Srev.mu(:)); sig = single(Srev.sig(:));
FsModel = double(Srev.FsModel); Cmodel = C; Tmodel = T;
chanLabels = cellstr(string(Srev.chanLabels(:)));
spikeScoutMeta = struct('mu',mu,'sig',sig,'FsModel',FsModel, ...
    'Cmodel',Cmodel,'Tmodel',Tmodel,'chanLabels',{chanLabels}, ...
    'sourceDatasetFile',opts.reviewerDatasetFile,'packedFromModelFile',opts.modelFile, ...
    'packedOn',datestr(now),'note','Manoj plus clinical positive fine-tuning; original Manoj normalization.');
if opts.initializeFromScratch
    spikeScoutMeta.note = 'Fresh combined Manoj/clinical training; all weights reinitialized; original training normalization.';
end

outDir = fileparts(opts.outModel);
if ~isempty(outDir) && ~exist(outDir, 'dir')
    mkdir(outDir);
end

save(opts.outModel, ...
    'bestNet','netFinal','bestEpoch','opts','architectureModelFile','architectureInfo','augmentationInfo','checkpointInfo', ...
    'initialModelBestEpoch','spikeScoutMeta','mu','sig','FsModel','Cmodel','Tmodel','chanLabels','samplingInfo', ...
    'trainAcc0','trainLoss0','valAcc0','valLoss0','testAcc0','testLoss0', ...
    'trainAcc','trainLoss','valAcc','valLoss','testAcc','testLoss', ...
    'yPredTrain','yPredVal','yPredTest','pTrain','pVal','pTest', ...
    'yPredVal0','yPredTest0','pVal0','pTest0', ...
    'trainLossHistory','reviewTrainAccHistory','reviewTrainLossHistory', ...
    'valAccHistory','valLossHistory','testAccHistory','testLossHistory','polarityFlipCountHistory', ...
    '-v7.3');

if opts.initializeFromScratch
    fprintf('\nSaved fresh combined-data SpikeScout bundle:\n%s\n',opts.outModel);
else
    fprintf('\nSaved clinical fine-tuning SpikeScout bundle:\n%s\n',opts.outModel);
end

results = struct();
results.outModel = opts.outModel;
results.bestEpoch = bestEpoch;
results.initializeFromScratch = logical(opts.initializeFromScratch);
results.initialModelBestEpoch = initialModelBestEpoch;
results.checkpointInfo = checkpointInfo;
results.reviewerDatasetFile = opts.reviewerDatasetFile;
results.modelFile = opts.modelFile;
results.architectureModelFile = architectureModelFile;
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
results.samplingInfo = rmfield_if_present(samplingInfo,'batchRows');
results.polarityFlipCountHistory = polarityFlipCountHistory;
results.opts = opts;

end

function S = rmfield_if_present(S,name)
if isfield(S,name), S = rmfield(S,name); end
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
    architectureInfo.learnableResetVerified = true;
    architectureInfo.stateResetVerified = true;
    architectureInfo.nLearnableTensors = height(net.Learnables);
    architectureInfo.rngSeed = opts.rngSeed;
    architectureInfo.created = datestr(now);
end

function net = reset_network_learnables(net)

    L = net.Learnables;
    assert(~isempty(L),'Architecture template has no learnable parameters.');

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

    originalValues = L.Value;
    L.Value = newValues;
    % Match Layer/Parameter/Value entries, as with a gradient update table.
    % https://www.mathworks.com/help/deeplearning/ref/dlupdate.html
    net = dlupdate(@replace_parameter_value,net,L);
    actual = net.Learnables;
    assert(isequal(string(actual.Layer),string(L.Layer)) && ...
        isequal(string(actual.Parameter),string(L.Parameter)), ...
        'Learnable parameter identities changed during initialization.');
    nChanged = 0;
    for ii = 1:height(L)
        expected = gather(parameter_data(L.Value{ii}));
        observed = gather(parameter_data(actual.Value{ii}));
        assert(isequal(expected,observed),'Fresh parameter initialization failed at row %d.',ii);
        nChanged = nChanged + ~isequal(gather(parameter_data(originalValues{ii})),observed);
    end
    assert(nChanged>0,'Fresh initialization did not change any learned tensors.');
    fprintf('Verified fresh initialization of %d learnable tensors; %d differ from the template.\n',height(L),nChanged);
end

function y = initialize_parameter_like(x, paramName)

    data = parameter_data(x);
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

function y = replace_parameter_value(~,replacement)
y = replacement;
end

function data = parameter_data(value)
if isa(value,'dlarray'), data = extractdata(value);
else, data = value; end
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
        data = parameter_data(S.Value{ii});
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
    net.State = S;
    actual = net.State;
    assert(isequal(string(actual.Layer),string(S.Layer)) && ...
        isequal(string(actual.Parameter),string(S.Parameter)), ...
        'State identities changed during fresh initialization.');
    for ii = 1:height(S)
        assert(isequal(gather(parameter_data(actual.Value{ii})),gather(parameter_data(S.Value{ii}))), ...
            'Could not reset architecture state at row %d.',ii);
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
