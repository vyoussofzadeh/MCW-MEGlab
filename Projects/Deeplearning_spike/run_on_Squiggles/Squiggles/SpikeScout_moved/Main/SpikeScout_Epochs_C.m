function [X, audit] = SpikeScout_Epochs_C(R, onsetSec, windowSec)
% One shared epoching/normalization path for dataset creation and inference.
% onsetSec is seconds from the FIRST sample of the continuous recording.
% No absolute FIFF sample numbers or detector sample-clock guessing here.
if nargin<3, windowSec=[-0.250 0.500]; end
assert(isequal(windowSec,[-0.250 0.500]), ...
    'NormalizationC:Window','Keep the existing -250:+500 ms input window.');
onsetSec=double(onsetSec(:)); n=numel(onsetSec); C=size(R.data,1);
offsets=round(windowSec(1)*R.Fs):round(windowSec(2)*R.Fs);
centers=round(onsetSec*R.Fs)+1; keep=false(n,1); reason=strings(n,1);
for k=1:n
    ix=centers(k)+offsets;
    if ~isfinite(onsetSec(k)) || ix(1)<1 || ix(end)>size(R.data,2)
        reason(k)="outside_recording";
    elseif ~all(R.goodSamples(ix))
        reason(k)="edge_or_qc_interval";
    else
        keep(k)=true; reason(k)="kept";
    end
end
X=zeros(sum(keep),C,numel(offsets),'single'); row=0;
for k=find(keep).'
    row=row+1;
    v=SpikeScout_NormalizationC('apply',R.data(:,centers(k)+offsets),R.normalization);
    X(row,:,:)=reshape(v,[1 C numel(offsets)]);
end
audit=table((1:n).',onsetSec,centers,keep,reason, ...
    'VariableNames',{'InputRow','OnsetSec','SampleDS','Keep','Reason'});
end
