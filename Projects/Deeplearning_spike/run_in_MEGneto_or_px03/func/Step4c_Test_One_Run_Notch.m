function out = Step4c_Test_One_Run_Notch(previous, onsetSeconds)
% Compare a candidate 59-61 Hz notch with an EXISTING one-run DFT QC report.
% Usage: notchReport=Step4c_Test_One_Run_Notch(report);
% Optional second argument: known reviewed LOCAL spike onset seconds.
% No dataset/model/annotation writes and no changes to production C defaults.
need={'rawFile','preprocessSpec','lineNoiseQC','exampleAudit'};
assert(isstruct(previous) && isscalar(previous) && all(isfield(previous,need)), ...
    'Notch60C:Report','Pass the report returned by Step4c_Test_One_Run.');
assert(previous.preprocessSpec.lineFrequency==60, ...
    'Notch60C:Report','This candidate comparison is specifically for 60 Hz.');
assert(exist('ft_preprocessing','file')==2,'Notch60C:FieldTrip', ...
    'Keep the same FieldTrip installation on the path as for the previous QC.');
assert(~isfield(previous.preprocessSpec,'lineNoiseMethod') || ...
    strcmp(previous.preprocessSpec.lineNoiseMethod,'dft'), ...
    'Notch60C:Report','The previous report must use the DFT comparison.');
prep=previous.preprocessSpec; prep.lineNoiseMethod='none'; prep.lineFrequency=0;
fprintf('Re-reading the SAME run with 1-70 Hz filtering and no line removal...\n');
R=SpikeScout_Prepare_Run_C(previous.rawFile,prep);
old=previous.lineNoiseQC;
[found,ix]=ismember(string(old.ChannelLabels),R.channelLabels);
assert(all(found) && numel(unique(ix))==numel(ix), ...
    'Notch60C:Match','Previous QC channel labels no longer match the recording.');
fprintf('Applying candidate continuous 59-61 Hz zero-phase notch...\n');
[filtered,notchSpec]=SpikeScout_Notch60_C(R.data,R.Fs,R.normalization.badChannelMask);
Q=SpikeScout_LineNoise_QC(R.data(ix,:),filtered(ix,:),R.Fs, ...
    R.channelTypes(ix),R.goodSamples,old.Options);
assert(isequal(old.FrequencyHz,Q.FrequencyHz) && ...
    isequal(old.WindowCentersSec,Q.WindowCentersSec) && ...
    isequal(size(old.PSDBefore),size(Q.PSDBefore)), ...
    'Notch60C:Match','PSD windows or dimensions changed; repeat the original one-run QC.');
den=max(sqrt(sum(old.PSDBefore.^2,2)),realmin);
relativeError=max(sqrt(sum((Q.PSDBefore-old.PSDBefore).^2,2))./den);
assert(relativeError<1e-6,'Notch60C:Match', ...
    'Baseline spectra changed (relative error %.3g). Repeat the original one-run QC.',relativeError);
N=R; N.data=filtered;
fitOpts=struct('goodSamples',R.goodSamples,'badChannelMask',R.normalization.badChannelMask, ...
    'minimumCleanSamples',R.options.minimumCleanSamples,'clipLimit',R.options.clipLimit);
N.normalization=SpikeScout_NormalizationC('fit',N.data,N.channelTypes,fitOpts);
d=old.Summary; n=Q.Summary;
for k=1:numel(d), d(k).Method='Whole-run DFT'; end
for k=1:numel(n), n(k).Method='59-61 Hz notch'; end
comparison=struct2table([d(:);n(:)]); disp(comparison);
fprintf('Candidate run scales: mag %.6g T | grad %.6g T/m\n', ...
    N.normalization.scaleMag,N.normalization.scaleGrad);
names={'mag','grad'}; units={'fT/sqrt(Hz)','fT/cm/sqrt(Hz)'}; gain=[1e15 1e13];
colors=[0.5 0.5 0.5;0 0.35 0.75;0.85 0.25 0.05];
figPSD=figure('Name','C candidate notch versus current DFT','Color','w');
for k=1:2
    pick=strcmp(Q.ChannelTypes,names{k});
    curves=[sqrt(max(median(Q.PSDBefore(pick,:),1),realmin)); ...
        sqrt(max(median(old.PSDAfter(pick,:),1),realmin)); ...
        sqrt(max(median(Q.PSDAfter(pick,:),1),realmin))]*gain(k);
    for col=1:2
        subplot(2,2,(k-1)*2+col); hold on
        for j=1:3, semilogy(Q.FrequencyHz,curves(j,:),'Color',colors(j,:)); end
        set(gca,'YScale','log'); grid on
        if col==1, xlim([1 80]); else, xlim([55 65]); end
        xlabel('Frequency (Hz)'); ylabel(units{k}); title(names{k});
        legend('Band-pass only','Current DFT','Candidate notch','Location','best');
    end
end
figTime=figure('Name','C candidate notch residuals over time','Color','w');
for k=1:2
    pick=strcmp(Q.ChannelTypes,names{k}); subplot(2,1,k); hold on
    plot(Q.WindowCentersSec,median(Q.WindowLineExcessBefore_dB(:,pick),2),'Color',colors(1,:));
    plot(Q.WindowCentersSec,median(old.WindowLineExcessAfter_dB(:,pick),2),'Color',colors(2,:));
    plot(Q.WindowCentersSec,median(Q.WindowLineExcessAfter_dB(:,pick),2),'Color',colors(3,:));
    grid on; xlabel('Recording time (s)'); ylabel('Line excess (dB)'); title(names{k});
    legend('Band-pass only','Current DFT','Candidate notch','Location','best');
end
if nargin<2 || isempty(onsetSeconds), onsetSeconds=previous.exampleAudit.OnsetSec; end
R.normalization=N.normalization; % common scale for visible waveform comparison
[XB,AB]=SpikeScout_Epochs_C(R,onsetSeconds); [XN,AN]=SpikeScout_Epochs_C(N,onsetSeconds);
assert(isequal(AB.Keep,AN.Keep) && any(AN.Keep), ...
    'Notch60C:Epochs','No matching clean example epoch remains.');
used=find(AN.Keep); ne=min(3,size(XN,1));
figEpoch=figure('Name','C candidate notch waveform inspection','Color','w');
for k=1:ne
    b=squeeze(XB(k,:,:)); a=squeeze(XN(k,:,:)); peak=max(abs(a),[],2);
    peak(N.normalization.badChannelMask)=-Inf; [~,ch]=max(peak);
    subplot(ne,1,k); plot((-50:100)/R.Fs,b(ch,:),'Color',colors(1,:)); hold on
    plot((-50:100)/R.Fs,a(ch,:),'Color',colors(3,:)); grid on
    xlabel('Time relative to center (s)'); ylabel('Common robust-scaled amplitude');
    title(sprintf('Example at %.3f s | %s; confirm against reviewed spikes', ...
        AN.OnsetSec(used(k)),char(R.channelLabels(ch))));
    legend('Band-pass only','Candidate notch','Location','best');
end
out=struct('rawFile',previous.rawFile,'candidateNotchSpec',notchSpec, ...
    'candidateNormalization',N.normalization,'comparison',comparison, ...
    'lineNoiseQC',Q,'exampleAudit',AN,'figures',[figPSD figTime figEpoch], ...
    'baselinePSDRelativeError',relativeError,'productionDefaultsChanged',false);
fprintf('Inspect reviewed spike shapes and residual spectra before adopting this candidate.\n');
fprintf('The 59-61 Hz dip also removes activity in that band; noise reduction alone is not proof of better classification.\n');
fprintf('Production preprocessing and existing datasets/models are unchanged.\n');
end
