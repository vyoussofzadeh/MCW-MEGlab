function report = Step4c_Test_One_Run(rawFile, in)
% One-recording C QC: DFT off versus on, physical-unit PSDs and example epochs.
% Uses the production preprocessing helper twice; never builds/trains a model,
% modifies annotation files, or writes over a dataset. Figures are not auto-saved.
% Usage: report=Step4c_Test_One_Run; or pass rawFile and optional settings.
if nargin<1 || isempty(rawFile)
    [f,p]=uigetfile({'*.fif;*.fif.gz','Continuous FIF recordings'}, ...
        'Choose ONE continuous MEG recording');
    assert(~isequal(f,0),'NormalizationC:Cancelled','No recording selected.');
    rawFile=fullfile(p,f);
end
if nargin<2, in=struct(); end
o=struct('ftRoot','/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022', ...
    'preprocess',struct(),'onsetSeconds',[],'lineFrequency',60,'psdWindowSec',5);
f=fieldnames(in);
for k=1:numel(f)
    assert(isfield(o,f{k}),'NormalizationC:Options','Unknown QC option: %s',f{k});
    o.(f{k})=in.(f{k});
end
assert(isscalar(o.lineFrequency) && ismember(o.lineFrequency,[50 60]), ...
    'NormalizationC:Options','Choose lineFrequency=50 or 60.');
if exist('ft_preprocessing','file')~=2
    assert(isfolder(o.ftRoot),'NormalizationC:FieldTrip','FieldTrip not found.');
    addpath(o.ftRoot); ft_defaults;
end
prep=o.preprocess; prep.lineNoiseMethod='none'; prep.lineFrequency=0;
fprintf('1/2: same continuous 1-70 Hz pipeline, line removal OFF\n');
B=SpikeScout_Prepare_Run_C(rawFile,prep);
prep.lineNoiseMethod='dft'; prep.lineFrequency=o.lineFrequency; prep.channelLabels=B.channelLabels;
fprintf('2/2: same continuous 1-70 Hz pipeline, %g Hz DFT removal ON\n',o.lineFrequency);
A=SpikeScout_Prepare_Run_C(rawFile,prep);
assert(A.Fs==B.Fs && isequal(A.channelLabels,B.channelLabels) && ...
    isequal(size(A.data),size(B.data)), ...
    'NormalizationC:QC','Before/after channel or time dimensions differ.');
good=A.goodSamples & B.goodSamples;
keepChannels=~A.normalization.badChannelMask & ~B.normalization.badChannelMask & ...
    A.normalization.usableScaleChannels & B.normalization.usableScaleChannels;
qopts=struct('windowSec',o.psdWindowSec,'lineFrequency',o.lineFrequency);
Q=SpikeScout_LineNoise_QC(B.data(keepChannels,:),A.data(keepChannels,:), ...
    A.Fs,A.channelTypes(keepChannels),good,qopts);
Q.ChannelLabels=A.channelLabels(keepChannels);
summary=struct2table(Q.Summary); disp(summary);
fprintf('Clean PSD windows: %d (%.1f seconds, 50%% overlap)\n',Q.NWindows,o.psdWindowSec);
fprintf('Run scales AFTER line removal: mag %.6g T | grad %.6g T/m\n', ...
    A.normalization.scaleMag,A.normalization.scaleGrad);
fprintf('Normalization uses two shared scales; zero-spike runs are also valid for this QC.\n');
figPSD=figure('Name','C one-run line-noise spectra','Color','w');
names={'mag','grad'}; conversion=[1e15 1e13]; units={'fT/sqrt(Hz)','fT/cm/sqrt(Hz)'};
for k=1:2
    pick=strcmp(Q.ChannelTypes,names{k});
    b=sqrt(max(median(Q.PSDBefore(pick,:),1),realmin))*conversion(k);
    a=sqrt(max(median(Q.PSDAfter(pick,:),1),realmin))*conversion(k);
    for col=1:2
        subplot(2,2,(k-1)*2+col);
        semilogy(Q.FrequencyHz,b,'Color',[0.7 0.25 0.1]); hold on
        semilogy(Q.FrequencyHz,a,'Color',[0 0.35 0.75]); grid on
        if col==1, xlim([1 80]); else, xlim(o.lineFrequency+[-5 5]); end
        xlabel('Frequency (Hz)'); ylabel(units{k});
        title(sprintf('%s: median across good channels',names{k}));
        legend('DFT off','DFT on','Location','best');
    end
end
figTime=figure('Name','C line-noise variation across the run','Color','w');
for k=1:2
    pick=strcmp(Q.ChannelTypes,names{k}); subplot(2,1,k);
    plot(Q.WindowCentersSec,median(Q.WindowLineExcessBefore_dB(:,pick),2), ...
        'Color',[0.7 0.25 0.1]); hold on
    plot(Q.WindowCentersSec,median(Q.WindowLineExcessAfter_dB(:,pick),2), ...
        'Color',[0 0.35 0.75]); grid on
    xlabel('Time from recording start (s)'); ylabel('Line excess (dB)');
    title(sprintf('%s: line peak relative to nearby spectrum',names{k}));
    legend('DFT off','DFT on','Location','best');
end
onsets=double(o.onsetSeconds(:)); exampleLabel='requested event';
if isempty(onsets)
    centers=(1:size(A.data,2)).'; lo=centers-50; hi=centers+100;
    centers=centers(lo>=1 & hi<=size(A.data,2));
    prefix=[0 cumsum(~good)];
    centers=centers(prefix(centers+100+1)-prefix(centers-50)==0);
    assert(~isempty(centers),'NormalizationC:QC','No clean example epoch remains.');
    chosen=unique(round(linspace(1,numel(centers),min(3,numel(centers)))));
    onsets=(centers(chosen)-1)/A.Fs;
    exampleLabel='automatic example (not an annotated spike)';
end
% Both traces use AFTER-run scales so normalization changes do not disguise
% the actual effect of line removal. The PSD comparison above uses raw units.
B.normalization=A.normalization; A.goodSamples=good; B.goodSamples=good;
[XA,EA]=SpikeScout_Epochs_C(A,onsets); [XB,EB]=SpikeScout_Epochs_C(B,onsets);
assert(isequal(EA.Keep,EB.Keep),'NormalizationC:QC','Example epoch masks differ.');
assert(any(EA.Keep),'NormalizationC:QC','No requested epoch passes the window/QC checks.');
n=min(3,size(XA,1)); used=find(EA.Keep); t=(-50:100)/A.Fs;
figEpoch=figure('Name','C example epochs with a common normalization scale','Color','w');
for k=1:n
    after=squeeze(XA(k,:,:)); before=squeeze(XB(k,:,:));
    amplitude=max(abs(after),[],2); amplitude(~keepChannels)=-Inf;
    [~,ch]=max(amplitude);
    subplot(n,1,k); plot(t,before(ch,:),'Color',[0.7 0.25 0.1]); hold on
    plot(t,after(ch,:),'Color',[0 0.35 0.75]); grid on
    xlabel('Time relative to epoch center (s)'); ylabel('Robust normalized amplitude');
    title(sprintf('%s | %.3f s | %s',exampleLabel,onsets(used(k)),char(A.channelLabels(ch))));
    legend('DFT off','DFT on','Location','best');
end
report=struct('rawFile',char(rawFile),'preprocessSpec',A.options, ...
    'normalization',A.normalization,'lineNoiseQC',Q,'summary',summary, ...
    'exampleAudit',EA,'figures',[figPSD figTime figEpoch]);
fprintf('Positive reduction dB means lower power in the %.1f-%.1f Hz line band.\n', ...
    o.lineFrequency-0.5,o.lineFrequency+0.5);
fprintf('Inspect residual peaks, worst-channel results, and time variation; no automatic pass threshold is imposed.\n');
fprintf('QC only: no training, annotation changes, or dataset writes were performed.\n');
end
