function Q = SpikeScout_LineNoise_QC(before, after, Fs, channelTypes, goodSamples, in)
% Toolbox-independent Welch QC in physical units, with time-resolved results.
% Compare arrays with identical sampling, channels and preprocessing EXCEPT
% line removal. Do not independently normalize the two arrays before this call.
if nargin<6, in=struct(); end
o=struct('windowSec',5,'overlapFraction',0.5,'lineFrequency',60);
f=fieldnames(in);
for k=1:numel(f)
    assert(isfield(o,f{k}),'LineNoiseQC:Options','Unknown option: %s',f{k});
    o.(f{k})=in.(f{k});
end
assert(isnumeric(before) && isreal(before) && ismatrix(before) && ...
    isnumeric(after) && isreal(after) && isequal(size(before),size(after)), ...
    'LineNoiseQC:Dimensions','Before/after arrays must have identical C-by-T dimensions.');
assert(isscalar(Fs) && isfinite(Fs) && Fs>0 && isscalar(o.windowSec) && ...
    isfinite(o.windowSec) && o.windowSec>0 && ...
    isscalar(o.overlapFraction) && o.overlapFraction>=0 && o.overlapFraction<1 && ...
    isscalar(o.lineFrequency) && isfinite(o.lineFrequency) && ...
    o.lineFrequency>3 && o.lineFrequency+3<Fs/2, ...
    'LineNoiseQC:Options','Invalid sampling, window, overlap or line-frequency settings.');
if iscell(channelTypes), types=channelTypes(:); else, types=cellstr(channelTypes); types=types(:); end
types=cellfun(@(v) lower(strtrim(char(v))),types,'UniformOutput',false);
assert(numel(types)==size(before,1) && all(ismember(types,{'mag','grad'})), ...
    'LineNoiseQC:Types','Supply one mag/grad type per channel.');
assert(islogical(goodSamples) && isvector(goodSamples) && ...
    numel(goodSamples)==size(before,2), ...
    'LineNoiseQC:Mask','goodSamples must be a logical time mask.');
goodSamples=goodSamples(:).';
goodSamples=goodSamples & all(isfinite(before),1) & all(isfinite(after),1);
nwin=round(o.windowSec*Fs); step=max(1,round(nwin*(1-o.overlapFraction)));
assert(nwin>=4 && size(before,2)>=nwin, ...
    'LineNoiseQC:Windows','Recording is shorter than one PSD window.');
starts=1:step:(size(before,2)-nwin+1);
prefix=[0 cumsum(~goodSamples)];
starts=starts(prefix(starts+nwin)-prefix(starts)==0);
assert(~isempty(starts),'LineNoiseQC:Windows','No complete clean PSD window remains after QC.');
w=0.5-0.5*cos(2*pi*(0:nwin-1)/nwin); % periodic Hann
frequency=(0:floor(nwin/2))*Fs/nwin;
lineBins=abs(frequency-o.lineFrequency)<=0.5;
sideBins=(frequency>=o.lineFrequency-3 & frequency<=o.lineFrequency-1) | ...
    (frequency>=o.lineFrequency+1 & frequency<=o.lineFrequency+3);
assert(any(lineBins) && any(sideBins),'LineNoiseQC:Windows','Increase PSD window length.');
nb=size(before,1); nf=numel(frequency); nw=numel(starts);
sumBefore=zeros(nb,nf); sumAfter=zeros(nb,nf);
bandBefore=zeros(nw,nb); bandAfter=zeros(nw,nb);
excessBefore=zeros(nw,nb); excessAfter=zeros(nw,nb);
for k=1:nw
    ix=starts(k)+(0:nwin-1);
    b=periodogram_ct(before(:,ix),w,Fs);
    a=periodogram_ct(after(:,ix),w,Fs);
    sumBefore=sumBefore+b; sumAfter=sumAfter+a;
    bandBefore(k,:)=mean(b(:,lineBins),2).';
    bandAfter(k,:)=mean(a(:,lineBins),2).';
    excessBefore(k,:)=line_excess(b,lineBins,sideBins).';
    excessAfter(k,:)=line_excess(a,lineBins,sideBins).';
end
psdBefore=sumBefore/nw; psdAfter=sumAfter/nw;
reduction=10*log10(max(mean(psdBefore(:,lineBins),2),realmin)./ ...
    max(mean(psdAfter(:,lineBins),2),realmin));
residual=line_excess(psdAfter,lineBins,sideBins);
names={'mag','grad'}; summary=struct([]);
for k=1:2
    pick=strcmp(types,names{k});
    summary(k).SensorType=names{k};
    summary(k).NChannels=sum(pick);
    if any(pick)
        summary(k).MedianLineBandReduction_dB=median(reduction(pick));
        summary(k).MedianResidualExcess_dB=median(residual(pick));
        summary(k).WorstResidualExcess_dB=max(residual(pick));
    else
        summary(k).MedianLineBandReduction_dB=NaN;
        summary(k).MedianResidualExcess_dB=NaN;
        summary(k).WorstResidualExcess_dB=NaN;
    end
end
Q=struct('FrequencyHz',frequency,'PSDBefore',psdBefore,'PSDAfter',psdAfter, ...
    'WindowCentersSec',(starts(:)-1+(nwin-1)/2)/Fs, ...
    'WindowLinePowerBefore',bandBefore,'WindowLinePowerAfter',bandAfter, ...
    'WindowLineExcessBefore_dB',excessBefore,'WindowLineExcessAfter_dB',excessAfter, ...
    'ChannelReduction_dB',reduction,'ChannelResidualExcess_dB',residual, ...
    'ChannelTypes',{types},'Summary',summary,'NWindows',nw,'Options',o);
end

function P=periodogram_ct(X,w,Fs)
X=double(X); X=bsxfun(@minus,X,mean(X,2));
F=fft(bsxfun(@times,X,w),[],2); n=numel(w);
P=abs(F(:,1:floor(n/2)+1)).^2/(Fs*sum(w.^2));
if rem(n,2)==0, P(:,2:end-1)=2*P(:,2:end-1);
else, P(:,2:end)=2*P(:,2:end); end
end
function x=line_excess(P,lineBins,sideBins)
x=10*log10(max(max(P(:,lineBins),[],2),realmin)./ ...
    max(median(P(:,sideBins),2),realmin));
end
