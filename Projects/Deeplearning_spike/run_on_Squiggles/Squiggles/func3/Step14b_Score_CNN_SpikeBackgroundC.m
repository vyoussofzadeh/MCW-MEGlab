function [Scores, metrics] = Step14b_Score_CNN_SpikeBackgroundC(modelFile, evaluationFile, split, decisionThreshold)
% Score a trained CNN on a held-out spike-versus-sampled-background benchmark.
% split defaults to 'val'. For test, supply validation metrics.threshold as argument 4.
if nargin<3, split="val"; end
if nargin<4, decisionThreshold=[]; end
split = string(split);
assert(isscalar(split) && any(split==["val","test"]),'Choose split val or test.');
if split=="test"
    assert(isscalar(decisionThreshold) && isfinite(decisionThreshold) && ...
        decisionThreshold>=0 && decisionThreshold<=1, ...
        'For test, pass the fixed threshold returned by validation metrics.threshold.');
end
assert(isfile(modelFile) && isfile(evaluationFile),'A model or evaluation file is missing.');
M = load(modelFile,'bestNet','bestEpoch','opts','spikeScoutMeta');
D = load(evaluationFile,'evalInfo','preprocessSpec','chanLabels','EvaluationEpochs',char("y_"+split));
assert(isfield(D,'evalInfo') && D.evalInfo.complete && D.evalInfo.evaluationOnly, ...
    'Expected a completed Step14a evaluation-only file.');
assert(isfield(M,'bestEpoch') && isscalar(M.bestEpoch) && M.bestEpoch>0 && ...
    isa(M.bestNet,'dlnetwork'),'Use a trained checkpoint with bestEpoch >= 1.');
assert(isfield(M,'spikeScoutMeta') && isfield(M,'opts') && ...
    isfield(M.opts,'applySoftmaxToOutput'),'Expected a saved Normalization C CNN bundle.');
a = M.spikeScoutMeta.preprocessSpec;
b = D.preprocessSpec;
assert(isequal(a.bpFreq,b.bpFreq) && strcmp(a.lineNoiseMethod,b.lineNoiseMethod) && ...
    a.lineFrequency==b.lineFrequency && a.Fs==b.Fs && a.bpOrder==b.bpOrder, ...
    'Model and benchmark preprocessing differ.');
assert(strcmp(M.spikeScoutMeta.normalization.version,'run_type_robust_v1'), ...
    'Expected a Normalization C model.');
y = double(D.("y_"+split)(:));
assert(all(ismember(y,[0 1])) && any(y==0) && any(y==1),'Expected both binary classes.');
E = sortrows(D.EvaluationEpochs(D.EvaluationEpochs.Split==split,:),'EpochRow');
assert(isequal(E.EpochRow,(1:numel(y))') && isequal(double(E.Label),y), ...
    'Evaluation row metadata and labels disagree.');
assert(isequal(regexprep(upper(string(M.spikeScoutMeta.chanLabels(:))),'\s+',''), ...
    regexprep(upper(string(D.chanLabels(:))),'\s+','')), ...
    'Model and evaluation sensor order differ.');
assert(isfield(M.opts,'reviewerDatasetFile') && isfile(M.opts.reviewerDatasetFile), ...
    'The model training dataset is unavailable for the subject-overlap check.');
H = load(M.opts.reviewerDatasetFile,'subject_id_train');
assert(isempty(intersect(subject_key(H.subject_id_train),subject_key(E.Subject))), ...
    'The selected model was trained on an evaluation subject.');
data = matfile(evaluationFile);
net = dlupdate(@gather,M.bestNet);
inputClass = class(net.Layers(1));
p = zeros(numel(y),1);
for first=1:64:numel(y)
    rows = first:min(first+63,numel(y));
    X = data.(char("X_"+split))(rows,1:306,1:151);
    if contains(inputClass,'ImageInputLayer')
        X = reshape(single(X),[numel(rows),306,151,1]);
        dlX = dlarray(permute(X,[2 3 4 1]),'SSCB');
    elseif contains(inputClass,'SequenceInputLayer')
        dlX = dlarray(permute(single(X),[2 3 1]),'CTB');
    else
        error('Unsupported input layer type: %s',inputClass);
    end
    Y = predict(net,dlX);
    if M.opts.applySoftmaxToOutput, Y=softmax(Y); end
    P = double(gather(extractdata(Y)));
    assert(isequal(size(P),[2,numel(rows)]) && all(isfinite(P(:))) && ...
        all(P(:)>=0 & P(:)<=1) && all(abs(sum(P,1)-1)<1e-4), ...
        'CNN output is not a two-class probability array.');
    p(rows) = P(2,:)';
end
Scores = E;
Scores.CNNSpikeScore = p;
[fpr,tpr,~,auroc] = perfcurve(y,p,1);
[recall,precision,~,prAUC] = perfcurve(y,p,1,'XCrit','reca','YCrit','prec');
% Threshold-grouped, non-interpolated average precision handles tied scores.
[s,order] = sort(p,'descend');
cumulativeTP = cumsum(y(order)==1);
ends = [find(diff(s)~=0);numel(s)];
groupRecall = cumulativeTP(ends)/nnz(y==1);
groupPrecision = cumulativeTP(ends)./ends;
AP = sum(diff([0;groupRecall]).*groupPrecision);
if isempty(decisionThreshold)
    positiveScores = sort(p(y==1),'descend');
    decisionThreshold = positiveScores(ceil(0.9*nnz(y==1)));
    thresholdSource = "validation_target_90pct_recall";
else
    assert(isscalar(decisionThreshold) && isfinite(decisionThreshold) && ...
        decisionThreshold>=0 && decisionThreshold<=1,'Invalid supplied threshold.');
    thresholdSource = "supplied_fixed_threshold";
end
flagged = p>=decisionThreshold;
TP = nnz(flagged & y==1);
FP = nnz(flagged & y==0);
metrics = struct('split',split,'bestEpoch',M.bestEpoch,'n',numel(y), ...
    'spikePrevalence',mean(y==1),'AUROC',auroc,'AP',AP,'prAUC',prAUC, ...
    'threshold',decisionThreshold,'thresholdSource',thresholdSource,'recallAtThreshold',TP/nnz(y==1), ...
    'precisionAtThreshold',TP/max(nnz(flagged),1),'nFlagged',nnz(flagged),'TP',TP,'FP',FP);
[folder,stem] = fileparts(modelFile);
outFile = fullfile(folder,[stem '_' char(split) '_spikeBackground_' ...
    datestr(now,'yyyymmdd_HHMMSS') '.mat']);
assert(~isfile(outFile),'Score output already exists. Retry with a fresh timestamp.');
save(outFile,'Scores','metrics','modelFile','evaluationFile', ...
    'fpr','tpr','recall','precision');
fprintf('%s spike/background | epoch %d | AUROC %.3f | AP %.3f | PR-AUC %.3f\n', ...
    split,M.bestEpoch,auroc,AP,prAUC);
fprintf('Recall %.1f%% | precision %.1f%% | flagged %d/%d | no-spike flags %d\n', ...
    100*metrics.recallAtThreshold,100*metrics.precisionAtThreshold,metrics.nFlagged,numel(y),FP);
fprintf('Saved scores: %s\n',outFile);
end
function key = subject_key(x)
key = regexprep(lower(strtrim(string(x))),'_run_?\d+.*$','');
key = regexprep(key,'[^a-z0-9]','');
end