function [Summary, Scores] = Step14f_Compare_CNNs_On_Reviewer_CandidatesC(modelFiles, datasetFile, recallTarget)
% Compare trained C CNNs on the same held-out detector candidate windows.
% candidate_rejected is the pipeline label for candidates unmatched to
% Manoj's accepted marks. Thresholds are selected on val and applied to test.
if nargin < 3 || isempty(recallTarget), recallTarget = 0.90; end
validateattributes(recallTarget, {'numeric'}, {'scalar','real','finite','>',0,'<=',1});
modelFiles = string(modelFiles);
modelFiles = modelFiles(:);
assert(~isempty(modelFiles) && all(isfile(modelFiles)) && isfile(datasetFile), ...
    'Supply existing model files and the matching candidate dataset.');

required = {'y_val','y_test','event_uid_val','event_uid_test','EventPlan', ...
    'normalizationC','preprocessSpec','chanLabels','FsModel','buildInfo'};
info = whos('-file', datasetFile);
assert(all(ismember(required,{info.name})), ...
    'Use a completed Manoj candidate dataset containing EventPlan and C metadata.');
D = load(datasetFile, required{:});
assert(D.buildInfo.complete && strcmp(D.normalizationC.version,'run_type_robust_v1'), ...
    'Expected a completed Normalization C dataset.');
EVal = candidate_rows(D.EventPlan, "val", D.y_val, D.event_uid_val);
ETest = candidate_rows(D.EventPlan, "test", D.y_test, D.event_uid_test);
valSubjects = subject_key(EVal.Subject);
testSubjects = subject_key(ETest.Subject);
assert(isempty(intersect(valSubjects,testSubjects)), 'Benchmark subject splits overlap.');
yVal = double(D.y_val(:));
yTest = double(D.y_test(:));
data = matfile(datasetFile);
assert(isequal(size(data,'X_val'),[numel(yVal) 306 151]) && ...
    isequal(size(data,'X_test'),[numel(yTest) 306 151]), ...
    'Candidate tensors and labels have inconsistent sizes.');

fprintf('Validation: %d marked spikes | %d unmatched detector candidates.\n', ...
    nnz(yVal==1), nnz(yVal==0));
fprintf('Test: %d marked spikes | %d unmatched detector candidates.\n', ...
    nnz(yTest==1), nnz(yTest==0));
summaries = cell(numel(modelFiles), 1);
allScores = cell(numel(modelFiles), 1);
for k = 1:numel(modelFiles)
    M = load(modelFiles(k), 'bestNet', 'bestEpoch', 'opts', 'spikeScoutMeta');
    assert(all(isfield(M,{'bestNet','bestEpoch','opts','spikeScoutMeta'})) && ...
        isscalar(M.bestEpoch) && isfinite(M.bestEpoch) && M.bestEpoch >= 1 && ...
        isa(M.bestNet,'dlnetwork') && ...
        contains(class(M.bestNet.Layers(1)),'SequenceInputLayer'), ...
        'Select a trained C sequence CNN: %s', modelFiles(k));
    meta = M.spikeScoutMeta;
    assert(strcmp(meta.normalization.version,D.normalizationC.version) && ...
        isequal(meta.FsModel,D.FsModel) && meta.Cmodel==306 && meta.Tmodel==151 && ...
        isequal(meta.windowSec,D.buildInfo.windowSec) && ...
        isequal(meta.classOrder,[0 1]) && ...
        isequal(string(meta.chanLabels(:)),string(D.chanLabels(:))), ...
        'Model normalization, channel order, window or class order differs from the benchmark.');
    check_preprocessing(meta.preprocessSpec,D.preprocessSpec);
    assert(isfield(M.opts,'applySoftmaxToOutput') && ~M.opts.applySoftmaxToOutput, ...
        'Expected a C CNN with a softmax output.');
    assert(~isfield(M.opts,'useReplay') || ~M.opts.useReplay, ...
        'Replay training requires an additional subject-overlap check.');
    assert(isfield(M.opts,'reviewerDatasetFile') && isfile(M.opts.reviewerDatasetFile), ...
        'Model training dataset is unavailable for checking subject overlap.');
    H = load(M.opts.reviewerDatasetFile, 'subject_id_train', 'subject_id_val');
    assert(all(isfield(H,{'subject_id_train','subject_id_val'})), ...
        'The model dataset lacks training or checkpoint-selection subject IDs.');
    trainSubjects = subject_key(H.subject_id_train);
    modelValSubjects = subject_key(H.subject_id_val);
    assert(isempty(intersect(trainSubjects,[valSubjects;testSubjects])) && ...
        isempty(intersect(modelValSubjects,testSubjects)), ...
        'A benchmark subject was used for training or a test subject for checkpoint selection.');

    [~, name] = fileparts(char(modelFiles(k)));
    fprintf('\nScoring %s | epoch %d\n', name, M.bestEpoch);
    net = dlupdate(@gather,M.bestNet);
    state = net.State;
    for j = 1:height(state), state.Value{j} = gather(state.Value{j}); end
    net.State = state;
    pVal = score_split(net,data,'X_val',numel(yVal));
    positiveScores = sort(pVal(yVal==1),'descend');
    cutoff = positiveScores(ceil(recallTarget * numel(positiveScores)));
    pTest = score_split(net,data,'X_test',numel(yTest));
    summaries{k} = [metrics_row(string(name),M.bestEpoch,"val",yVal,pVal,cutoff); ...
                    metrics_row(string(name),M.bestEpoch,"test",yTest,pTest,cutoff)];
    allScores{k} = [score_table(EVal,string(name),pVal,cutoff); ...
                    score_table(ETest,string(name),pTest,cutoff)];
end
Summary = vertcat(summaries{:});
Scores = vertcat(allScores{:});
disp(Summary)
end

function E = candidate_rows(P, split, labels, uids)
E = sortrows(P(P.Keep & string(P.Split)==split,:),'SplitRow');
y = double(labels(:));
assert(all(ismember(y,[0 1])) && any(y==1) && any(y==0) && ...
    isequal(double(E.SplitRow),(1:numel(y))') && ...
    isequal(double(E.Label),y) && isequal(string(E.EventUID(:)),string(uids(:))) && ...
    numel(unique(string(E.EventUID)))==height(E), ...
    'Candidate labels or event IDs do not match the saved %s tensor rows.',split);
assert(all(string(E.Source(y==0))=="candidate_rejected"), ...
    'The %s negative rows must come from rejected detector candidates.',split);
end

function check_preprocessing(modelSpec, dataSpec)
required = {'Fs','bpFreq','bpOrder','lineNoiseMethod','lineFrequency'};
assert(all(isfield(modelSpec,required)) && all(isfield(dataSpec,required)), ...
    'Missing model or candidate preprocessing settings.');
fields = [required {'notchBandHz','notchDesignOrder','edgeGuardSec', ...
    'minimumCleanSamples','clipLimit','badChannels','excludedIntervalsSec'}];
for j = 1:numel(fields)
    f = fields{j};
    if isfield(modelSpec,f) || isfield(dataSpec,f)
        assert(isfield(modelSpec,f) && isfield(dataSpec,f) && ...
            isequaln(modelSpec.(f),dataSpec.(f)), ...
            'Model and candidate preprocessing differ for %s.',f);
    end
end
end

function p = score_split(net, data, variable, n)
p = zeros(n,1);
for first = 1:64:n
    rows = first:min(first+63,n);
    X = data.(variable)(rows,1:306,1:151);
    dlX = dlarray(permute(single(X),[2 3 1]),'CTB');
    Y = predict(net,dlX);
    assert(isa(Y,'dlarray') && finddim(Y,'C')==1, ...
        'Expected the class dimension first.');
    P = double(gather(extractdata(Y)));
    assert(isequal(size(P),[2 numel(rows)]) && all(isfinite(P(:))) && ...
        all(P(:)>=0 & P(:)<=1) && all(abs(sum(P,1)-1)<1e-4), ...
        'Expected two softmax probabilities per candidate.');
    p(rows) = P(2,:).';
end
end

function T = metrics_row(name, epoch, split, y, p, cutoff)
keep = p >= cutoff;
TP = nnz(keep & y==1);
FP = nnz(keep & y==0);
nPos = nnz(y==1);
nNeg = nnz(y==0);
% Group tied scores before integrating the precision-recall steps.
[s, order] = sort(p,'descend');
groupEnds = [find(diff(s)~=0); numel(s)];
cumulativeTP = cumsum(y(order)==1);
recall = cumulativeTP(groupEnds) / nPos;
precision = cumulativeTP(groupEnds) ./ groupEnds;
AP = sum(diff([0; recall]) .* precision);
T = table(name, epoch, split, AP, cutoff, TP, nPos, 100*TP/nPos, ...
    FP, nNeg, 100*FP/nNeg, 100*TP/(TP+FP), ...
    'VariableNames',{'Model','Epoch','Split','AP','Cutoff','SpikesCaught', ...
    'Spikes','RecallPct','RejectedFlagged','Rejected','RejectedFlaggedPct','PrecisionPct'});
end

function T = score_table(E, name, p, cutoff)
T = E(:,{'Split','SplitRow','EventUID','Subject','Base','Source','Label'});
T.Model = repmat(name,height(T),1);
T.SpikeScore = p;
T.Flagged = p >= cutoff;
end

function key = subject_key(x)
key = regexprep(lower(strtrim(string(x(:)))),'_run_?\d+.*$','');
key = regexprep(key,'[^a-z0-9]','');
assert(all(~ismissing(key) & strlength(key)>0),'Missing subject ID.');
end

