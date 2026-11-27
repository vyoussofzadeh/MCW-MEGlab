function [chspikes,allspikes]=detMEGspikes_MR3(mydat,chlabels,cfg)
%Function detects candidate spike events in MEG/EEG data
%Adapted from detectpotentialspikes.m used for ECoG data (MR)

%Inputs:
%mydat is the MEG or EEG data Nchannels X Ntimesamples
%chlabels = string array with channel names
%minterval = minimum interval after a detercation before another detection
%zthresh=threshold in Z values,
%If revspikes=1,plot detections to accept or reject with visual review
%minterval=minumum interval between events in seconds

%Outputs:
%chspikedat (NchannelsXNchevents) sample indices at spike peaks in each ch
%allspikedat (Nallevents)vector with sample indices of all spike events


% 09/15/2022   MR Wrote it
% 06/06/2025   MR Changed to detect events based on global stats of the channel instead of local
% 07/18/2025   MR edited to detected spikes across all channels instead of ch-by-ch
% 07/30/2025   MR edited to find maxima over a window across all channels after each threshold crossing
% 07/30/2025   MR eliminated redundant definitions of eveWin and mininterval
% 07/31/2025   MR edited spike review code to center rev window on spike detction time-sample 

%Size up the input
[M,N]=size(mydat);%get number of channels timesamples
dtype=cfg.dtype;
fs=cfg.fs;
sdur=N/fs;
zthresh=cfg.zthresh;
minterval=cfg.minterval;%seconds to skip ahead after any spike detection
spikewin=minterval-0.05;%event window in seconds to find spike maxima- less than the sample to skip ahead
revspikes=cfg.revspikes;
spikeband=cfg.spikeband;
swin=fs*cfg.statswin;%number of samples over which local amplitude stats are estimated
eveWin=floor(spikewin*fs);
skipsamples=floor(minterval*fs);

%Filter data
fo=floor(5*fs/spikeband(1));%pick a filter order 5 periods of the lower freq in samples
fprintf('Filtering %s data...\n',dtype);
spikebanddat=ft_preproc_bandpassfilter(mydat,fs,spikeband,fo,'fir');
absrootbanddat=sqrt(abs(spikebanddat));
revband=[2 50];% band for visual review of spike & amplitude estimation
revbanddat=ft_preproc_bandpassfilter(mydat,fs,revband,fo,'fir');

scount=zeros([1 M]);
allscount=0;
sampsum=zeros([1 M]);
stimes=[];
allstimes=[];
skends=floor(swin/2);

%Define the global means and SD
gmean=mean(absrootbanddat,'all');
gvar=var(absrootbanddat(:),0,"all");
gsd=sqrt(gvar);

%First detect spikes independently on each channel
fprintf('Detecting transients in %s data....\n',dtype);
jj=skends+1;%counter to advance down time samples
while ((skends<jj) && (jj<N-skends))
    if (strcmp(cfg.statswinType,'global'))
        themean=gmean;
        thesd=gsd;
    elseif(strcmp(cfg.statswinType,'local'))
        lmean=mean(absrootbanddat(:,jj-skends:jj+skends),'all');%get local mean
        lsd=sqrt(var(absrootbanddat(:,jj-skends:jj+skends),0,'all'));%get local Std Dev
        themean=lmean;
        thesd=lsd;
    end
    %get the max value across all channels at this time point annd
    %index of channel with max
    [lmax,~]=max((absrootbanddat(:,jj)));
    if ((lmax-themean)/thesd >zthresh) % z global
        %Get max absolute value of signal in a  200ms window centered around
        %threshold crossing /from start of epoch to +100 ms / from -100 to end of epoch
        %to account for spikes near begining or end of epochs
        winstart=jj-eveWin; % start of search window
        winend=jj+eveWin; % end of search window
        dat= absrootbanddat(:, winstart:winend);
        [m,irows]=max(dat);
        [~,wint]=max(m);
        ch=irows(wint);
        spiket=winstart+wint;% gets index of the spike peak in the full data
        samp=peak2peak(revbanddat(ch,winstart:winend));% get the peak-to-trough spike amplitude
        if(revspikes)
            subplot(3,1,1);
            %define a window for plot centered on time sample index spiket
            winstart=spiket-floor(skends/2); % start of spike window
            winend=spiket+floor(skends/2); % end of spike window
            eventZs=(absrootbanddat(ch,winstart:winend)-themean)./thesd;%Z-transform the data
            plot(eventZs);%review full epoch
            %plot(absrootbanddat(ch,winstart:winend));%review square-root of abs data
            title(string(chlabels(ch)));
            xlim([0 skends]);
            %ylim([-20 50]);
            xline(floor(skends/2));
            subplot(3,1,2);
            plot(revbanddat(ch,winstart:winend));%review full epoch
            xlim([0 skends]);
            xline(floor(skends/2));%By defining the review window rel spiket ensure 
            if strcmp(dtype,'eeg')
                set(gca,'Ydir','reverse');
            end
            %ylim([-10 10]);
            subplot(3,1,3);
            plot((revbanddat(:,winstart:winend))');%review full epoch
            xlim([0 skends]);
            xline(floor(skends/2));%By defining the review window rel spiket ensure 
            if strcmp(dtype,'eeg')
                set(gca,'Ydir','reverse');
            end
            str=input('Accept spike? Hit-return to accept / n to reject...','s');
            if isempty(str)
                %increment spike counter at ch ii & record corresponding sample index spiket @ the peak
                scount(ch)=scount(ch)+1;
                stimes(ch,scount(ch))=spiket;
                allscount=allscount+1;
                allstimes(allscount)=spiket;%just record the time
                sampsum(ch)=sampsum(ch)+samp;%summate spike peak amplitudes at ch
                jj=jj+skipsamples;
            end
        elseif ~revspikes
            scount(ch)=scount(ch)+1;
            stimes(ch,scount(ch))=spiket;
            allscount=allscount+1;
            allstimes(allscount)=spiket;%just record the time --we sort this later
            sampsum(ch)=sampsum(ch)+samp;%summate spike peak amplitudes at ch
            jj=jj+skipsamples;
        else
            jj=jj+1;
        end%end of optional visual confirmation
    else
        jj=jj+1;
    end %End of conditional statement following a threshold crossing
end %end of while loop

if(revspikes)
    close;
end

% Assign the output quantities
chspikes=[];
% allspikes=[];
chspikes.stimes=stimes;
chspikes.srates=(scount./sdur)*3600;%get spikesrate/hour
chspikes.amps=sampsum./scount;% div element-by-element to get mean amps
allspikes=sort(allstimes);

fprintf('\n');
for ii=1:M
    fprintf('Detected %d spikes in Channel %s\n',scount(ii),string(chlabels(ii)));
    if(isnan(chspikes.amps(ii)))
        chspikes.amps(ii)=0.0;
    end
end

end %function end
