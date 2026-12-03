function results = Step8c_FineTune_Model_With_Feedback_unbalanced(optsIn)
%% ------------------------------------------------------------------------
% Step8c_FineTune_Model_With_Feedback_unbalanced.m
%
% Fine-tune an existing trained model using unbalanced weighted feedback epochs.
% Keeps the original validation/test sets fixed for monitoring.
%
% Recommended flow:
%   Step7a -> *_interactive_reviewed.mat
%   Step7b -> feedback_round01_epochs.mat
%   Step8  -> fine-tuned model MAT
%
% This version can mix reviewed feedback with a small random replay sample
% from the original training set to reduce catastrophic forgetting.
% -------------------------------------------------------------------------

clc;
if nargin < 1 || isempty(optsIn)
    optsIn = struct();
end

%% ======================== USER SETTINGS =================================

% Step7b output.
% opts.feedbackFile = '/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500/feedback_round01_unbalanced_weighted_epochs.mat';
% 
% % Leave empty to use feedback.modelFile saved by Step7b.
% opts.modelFile = '/data/MEG/Research/SpikeDetection/DL_model/Step5_lowmem_CNN1D_bp5_50_m250_p500_20260604_134703.mat';
% 
% % Leave empty to use datasetFile saved in the model / feedback file.
% opts.datasetFileOverride = '/data/MEG/Research/SpikeDetection/DL_model/dataset_DL_ready_win_m250_p500_bp5_50.mat';
% 
% opts.outModel = '/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500/Step8_model_feedback_round01_unbalanced_weighted_finetuned.mat';

opts.numEpochs = 1;
opts.miniBatchSize = 16;
opts.learnRate = 1e-6;

% Replay original training examples during fine-tuning.
% This is usually safer than training only on reviewed candidates.
opts.useReplay = true;
opts.replayPerFeedback = 2.0;       % conservative replay for unbalanced feedback
opts.maxReplayPerEpoch = 2048;      % cap for speed/memory
opts.balanceReplayClasses = true;

% If true, duplicate the minority feedback class so each feedback epoch is
% approximately balanced before adding replay examples.
opts.balanceFeedbackClasses = false;   % Keep all unbalanced weighted feedback rows as-is.

% Best model selection. 'valloss' is usually steadier than 'valacc'.
opts.bestMetric = 'valloss';        % 'valloss' or 'valacc'
opts.maxAllowedValAccDrop = 0.005; % absolute drop allowed when selecting by valloss

% Your older Step8 assumed the network already ends with softmax and returns
% probabilities. Leave this false for that case. Set true only if your
% dlnetwork returns raw logits.
opts.applySoftmaxToOutput = false;

opts = merge_opts(opts, optsIn);

useGPU = canUseGPU;
fprintf('Use GPU: %d\n', useGPU);

rng(1);

%% ======================== LOAD FEEDBACK =================================

F = load(opts.feedbackFile);
TfbAudit = [];

if isfield(F, 'feedback')
    feedback = F.feedback;
    Xfb = feedback.X;
    yfb = feedback.y(:);
    if isfield(feedback, 'w')
        wfb = feedback.w(:);
    else
        wfb = ones(size(yfb));
    end
    if isfield(feedback, 'T') && istable(feedback.T)
        TfbAudit = feedback.T;
    end
else
    feedback = struct();
    Xfb = F.X_feedback;
    yfb = F.y_feedback(:);
    if isfield(F, 'w_feedback')
        wfb = F.w_feedback(:);
    else
        wfb = ones(size(yfb));
    end
    if isfield(F, 'Tfeedback') && istable(F.Tfeedback)
        TfbAudit = F.Tfeedback;
    end
end

yfb = double(yfb(:));
wfb = double(wfb(:));

keep = yfb == 0 | yfb == 1;
Xfb = Xfb(keep,:,:);
yfb = yfb(keep);
wfb = wfb(keep);
if istable(TfbAudit) && height(TfbAudit) == numel(keep)
    TfbAudit = TfbAudit(keep,:);
end
wfb(~isfinite(wfb) | wfb <= 0) = 1;

if isempty(yfb)
    error('Feedback file has no usable labels 0/1: %s', opts.feedbackFile);
end

fprintf('\nFeedback data:\n');
fprintf('File: %s\n', opts.feedbackFile);
fprintf('Xfb: [%s]\n', num2str(size(Xfb)));
fprintf('True spikes:     %d\n', sum(yfb==1));
fprintf('False positives: %d\n', sum(yfb==0));
fprintf('Weighted spikes: %.1f | weighted no-spikes: %.1f\n', ...
    sum(wfb(yfb==1)), sum(wfb(yfb==0)));
print_template_feedback_summary(TfbAudit, yfb);

if numel(unique(yfb)) < 2
    warning('Feedback contains only one class. Fine-tuning may bias the model.');
end

C = size(Xfb,2);
T = size(Xfb,3);

%% ======================== LOAD MODEL ====================================

if isempty(opts.modelFile)
    if isfield(feedback, 'modelFile') && ~isempty(feedback.modelFile)
        opts.modelFile = feedback.modelFile;
    else
        error('Set opts.modelFile, or provide a Step7b feedback file with feedback.modelFile.');
    end
end

M = load(opts.modelFile);

if isfield(M, 'bestNet')
    net = M.bestNet;
elseif isfield(M, 'net')
    net = M.net;
else
    error('Model file does not contain bestNet or net.');
end

if ~isa(net, 'dlnetwork')
    error(['This Step8 script expects a dlnetwork saved as bestNet/net.\n' ...
           'Loaded model class is: %s'], class(net));
end

datasetFile = '';

if ~isempty(opts.datasetFileOverride)
    datasetFile = opts.datasetFileOverride;
elseif isfield(M, 'datasetFile') && ~isempty(M.datasetFile)
    datasetFile = M.datasetFile;
elseif isfield(feedback, 'datasetFile') && ~isempty(feedback.datasetFile)
    datasetFile = feedback.datasetFile;
end

datasetFile = char(datasetFile);

if isempty(datasetFile) || ~isfile(datasetFile)
    error('Could not find original datasetFile. Set opts.datasetFileOverride.');
end

fprintf('\nBase model:\n%s\n', opts.modelFile);
fprintf('\nBase dataset:\n%s\n', datasetFile);

%% ======================== LOAD ORIGINAL DATASET ==========================

[baseData, y_train, y_val, y_test, Cbase, Tbase] = open_base_dataset(datasetFile);

if Cbase ~= C || Tbase ~= T
    error('Feedback size is C=%d,T=%d but base dataset is C=%d,T=%d.', C, T, Cbase, Tbase);
end

fprintf('\nOriginal dataset labels:\n');
fprintf('Train labels: spike=%d, nospike=%d\n', sum(y_train==1), sum(y_train==0));
fprintf('Val labels:   spike=%d, nospike=%d\n', sum(y_val==1), sum(y_val==0));
fprintf('Test labels:  spike=%d, nospike=%d\n', sum(y_test==1), sum(y_test==0));

%% ======================== BASELINE EVALUATION ============================

[valAcc0, valLoss0, yPredVal0, pVal0] = evaluateModelBase( ...
    net, baseData, 'X_val', y_val, opts.miniBatchSize, C, T, useGPU, opts.applySoftmaxToOutput);

[testAcc0, testLoss0, yPredTest0, pTest0] = evaluateModelBase( ...
    net, baseData, 'X_test', y_test, opts.miniBatchSize, C, T, useGPU, opts.applySoftmaxToOutput);

[fbAcc0, fbLoss0, yPredFb0, pFb0] = evaluateModelArray( ...
    net, Xfb, yfb, opts.miniBatchSize, useGPU, opts.applySoftmaxToOutput);

fprintf('\nBefore fine-tuning:\n');
fprintf('Feedback acc %.2f%% | loss %.4f\n', 100*fbAcc0, fbLoss0);
fprintf('Val      acc %.2f%% | loss %.4f\n', 100*valAcc0, valLoss0);
fprintf('Test     acc %.2f%% | loss %.4f\n', 100*testAcc0, testLoss0);

%% ======================== FINE-TUNING LOOP ===============================

bestNet = net;
bestValAcc = valAcc0;
bestValLoss = valLoss0;
bestEpoch = 0;

trailingAvg = [];
trailingAvgSq = [];
iteration = 0;

trainLossHistory = [];
feedbackAccHistory = fbAcc0;
feedbackLossHistory = fbLoss0;
valAccHistory = valAcc0;
valLossHistory = valLoss0;
testAccHistory = testAcc0;
testLossHistory = testLoss0;

fprintf('\nStarting feedback fine-tuning...\n');

for epoch = 1:opts.numEpochs

    tic;

    idxFb = make_feedback_epoch_indices(yfb, opts.balanceFeedbackClasses);

    Xepoch = Xfb(idxFb,:,:);
    yepoch = yfb(idxFb);
    wepoch = wfb(idxFb);

    if opts.useReplay
        nReplay = min(round(numel(idxFb) * opts.replayPerFeedback), opts.maxReplayPerEpoch);
        idxReplay = make_replay_indices(y_train, nReplay, opts.balanceReplayClasses);

        Xreplay = read_base_X(baseData, 'X_train', idxReplay, C, T);
        yreplay = y_train(idxReplay);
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

    for s = 1:opts.miniBatchSize:Nepoch

        iteration = iteration + 1;

        e = min(s + opts.miniBatchSize - 1, Nepoch);
        idx = order(s:e);

        [dlX, dlT] = make_dlX_dlT_for_model(net, Xepoch(idx,:,:), yepoch(idx), useGPU);
        dlW = make_dlW_for_model(wepoch(idx), useGPU);

        [loss, gradients] = dlfeval(@modelGradients, net, dlX, dlT, dlW, opts.applySoftmaxToOutput);

        [net, trailingAvg, trailingAvgSq] = adamupdate( ...
            net, gradients, trailingAvg, trailingAvgSq, iteration, opts.learnRate);

        epochLoss = epochLoss + double(gather(extractdata(loss)));
        nBatches = nBatches + 1;
    end

    meanTrainLoss = epochLoss / max(nBatches,1);

    [fbAcc, fbLoss] = evaluateModelArray(net, Xfb, yfb, opts.miniBatchSize, useGPU, opts.applySoftmaxToOutput);
    [valAcc, valLoss] = evaluateModelBase(net, baseData, 'X_val', y_val, opts.miniBatchSize, C, T, useGPU, opts.applySoftmaxToOutput);
    [testAcc, testLoss] = evaluateModelBase(net, baseData, 'X_test', y_test, opts.miniBatchSize, C, T, useGPU, opts.applySoftmaxToOutput);

    trainLossHistory(end+1,1) = meanTrainLoss;
    feedbackAccHistory(end+1,1) = fbAcc;
    feedbackLossHistory(end+1,1) = fbLoss;
    valAccHistory(end+1,1) = valAcc;
    valLossHistory(end+1,1) = valLoss;
    testAccHistory(end+1,1) = testAcc;
    testLossHistory(end+1,1) = testLoss;

    fprintf(['Epoch %d/%d | train %.4f | feedback %.2f%%/%.4f | ' ...
             'val %.2f%%/%.4f | test %.2f%%/%.4f | replay=%d | %.1f sec\n'], ...
        epoch, opts.numEpochs, meanTrainLoss, ...
        100*fbAcc, fbLoss, 100*valAcc, valLoss, 100*testAcc, testLoss, ...
        numel(idxReplay), toc);

    if is_better_model(valAcc, valLoss, bestValAcc, bestValLoss, opts)
        bestValAcc = valAcc;
        bestValLoss = valLoss;
        bestNet = net;
        bestEpoch = epoch;

        fprintf('*** New best model at epoch %d: val acc %.2f%% | val loss %.4f ***\n', ...
            epoch, 100*valAcc, valLoss);
    end
end

%% ======================== FINAL EVALUATION ===============================

netFinal = net;
net = bestNet;

[fbAcc, fbLoss, yPredFb, pFb] = evaluateModelArray( ...
    net, Xfb, yfb, opts.miniBatchSize, useGPU, opts.applySoftmaxToOutput);

[valAcc, valLoss, yPredVal, pVal] = evaluateModelBase( ...
    net, baseData, 'X_val', y_val, opts.miniBatchSize, C, T, useGPU, opts.applySoftmaxToOutput);

[testAcc, testLoss, yPredTest, pTest] = evaluateModelBase( ...
    net, baseData, 'X_test', y_test, opts.miniBatchSize, C, T, useGPU, opts.applySoftmaxToOutput);

fprintf('\nBest fine-tuned epoch: %d\n', bestEpoch);
fprintf('Feedback acc %.2f%% | loss %.4f\n', 100*fbAcc, fbLoss);
fprintf('Val      acc %.2f%% | loss %.4f\n', 100*valAcc, valLoss);
fprintf('Test     acc %.2f%% | loss %.4f\n', 100*testAcc, testLoss);

%% ======================== SAVE UPDATED MODEL =============================

save(opts.outModel, ...
    'bestNet','netFinal','bestEpoch', ...
    'opts','feedback','datasetFile','wfb', ...
    'valAcc0','valLoss0','testAcc0','testLoss0','fbAcc0','fbLoss0', ...
    'valAcc','valLoss','testAcc','testLoss','fbAcc','fbLoss', ...
    'yPredVal0','yPredTest0','yPredFb0','pVal0','pTest0','pFb0', ...
    'yPredVal','yPredTest','yPredFb','pVal','pTest','pFb', ...
    'trainLossHistory','feedbackAccHistory','feedbackLossHistory', ...
    'valAccHistory','valLossHistory','testAccHistory','testLossHistory', ...
    '-v7.3');

fprintf('\nSaved fine-tuned model:\n%s\n', opts.outModel);

results = struct();
results.outModel = opts.outModel;
results.bestEpoch = bestEpoch;
results.feedbackFile = opts.feedbackFile;
results.modelFile = opts.modelFile;
results.datasetFile = datasetFile;
results.fbAcc0 = fbAcc0;
results.fbLoss0 = fbLoss0;
results.valAcc0 = valAcc0;
results.valLoss0 = valLoss0;
results.testAcc0 = testAcc0;
results.testLoss0 = testLoss0;
results.fbAcc = fbAcc;
results.fbLoss = fbLoss;
results.valAcc = valAcc;
results.valLoss = valLoss;
results.testAcc = testAcc;
results.testLoss = testLoss;
results.opts = opts;

end

%% ========================================================================
% Helper functions
% ========================================================================

function opts = merge_opts(opts, optsIn)
if nargin < 2 || isempty(optsIn)
    return;
end
f = fieldnames(optsIn);
for ii = 1:numel(f)
    opts.(f{ii}) = optsIn.(f{ii});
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

function [loss, gradients] = modelGradients(net, dlX, dlT, dlW, applySoftmaxToOutput)

    dlY = forward(net, dlX);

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

    if isnan(valAcc) || isnan(valLoss)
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