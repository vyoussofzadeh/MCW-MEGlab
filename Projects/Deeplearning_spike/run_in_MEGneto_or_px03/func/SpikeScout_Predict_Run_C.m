function [T, runStats] = SpikeScout_Predict_Run_C(modelFile, rawFile, onsetSeconds, in)
% Score candidate times in one full run using the SAME C preparation path.
% onsetSeconds are LOCAL seconds from the recording's first sample.
% Does not generate detector candidates or modify/export annotations.
if nargin<4, in=struct(); end
o=struct('ftRoot','/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022', ...
    'miniBatchSize',32,'badChannels',strings(0,1),'excludedIntervalsSec',zeros(0,2));
f=fieldnames(in);
for k=1:numel(f)
    assert(isfield(o,f{k}),'NormalizationC:Options','Unknown inference option: %s',f{k});
    o.(f{k})=in.(f{k});
end
assert(isscalar(o.miniBatchSize) && o.miniBatchSize>=1 && ...
    o.miniBatchSize==floor(o.miniBatchSize),'NormalizationC:Options','Invalid miniBatchSize.');
M=load(modelFile,'bestNet','spikeScoutMeta','normalizationC');
assert(isfield(M,'normalizationC') && strcmp(M.normalizationC.version,'run_type_robust_v1') && ...
    isfield(M,'spikeScoutMeta'),'NormalizationC:Model','Expected an experiment C model bundle.');
assert(isequal(M.spikeScoutMeta.classOrder,[0 1]), ...
    'NormalizationC:Classes','Expected output class order [no-spike spike].');
assert(isa(M.bestNet,'dlnetwork'),'NormalizationC:Network','Expected the Step12e dlnetwork.');
if exist('ft_preprocessing','file')~=2
    assert(isfolder(o.ftRoot),'NormalizationC:FieldTrip','FieldTrip not found.');
    addpath(o.ftRoot); ft_defaults;
end
prep=M.spikeScoutMeta.preprocessSpec;
prep.channelLabels=M.spikeScoutMeta.chanLabels;
prep.badChannels=o.badChannels; prep.excludedIntervalsSec=o.excludedIntervalsSec;
R=SpikeScout_Prepare_Run_C(rawFile,prep);
[X,T]=SpikeScout_Epochs_C(R,onsetSeconds,M.spikeScoutMeta.windowSec);
runStats=R.normalization; clear R
% Use CPU consistently, including running batch-normalization state.
net=dlupdate(@gather,M.bestNet); state=net.State;
for k=1:height(state), state.Value{k}=gather(state.Value{k}); end
net.State=state;
p=nan(height(T),1); kept=find(T.Keep);
for first=1:o.miniBatchSize:numel(kept)
    ix=first:min(first+o.miniBatchSize-1,numel(kept));
    dlX=dlarray(permute(X(ix,:,:),[2 1 3]),'CBT');
    score=predict(net,dlX);
    assert(isa(score,'dlarray') && finddim(score,'C')==1, ...
        'NormalizationC:Output','Expected class dimension first in network output.');
    score=squeeze(gather(extractdata(score)));
    assert(isequal(size(score),[2 numel(ix)]) && all(isfinite(score(:))) && ...
        all(score(:)>=0 & score(:)<=1) && all(abs(sum(score,1)-1)<1e-4), ...
        'NormalizationC:Output','Network must return two softmax probabilities per epoch.');
    p(kept(ix))=double(score(2,:)).';
end
T.SpikeProbability=p;
end
