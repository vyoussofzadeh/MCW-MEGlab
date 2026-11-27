clear, clc

%% Check FieldTrip
if ~exist('ft_freqanalysis', 'file')
    ft_path = '/opt/matlab_toolboxes/ft_packages/Stable_version/fieldtrip-master';
    addpath(ft_path); ft_defaults
end


%% All data load

basePath = '/data/MEG/Research/SpikeDectection';
folders = dir(fullfile(basePath, 'tsss*'));


allFifFiles = {};

% Build a list of all matching files
for i = 1:length(folders)
    if folders(i).isdir
        folderName = fullfile(basePath, folders(i).name);
        fifFiles = dir(fullfile(folderName, '*Clean_raw.fif'));  % Clean_raw.fif ( use for only selected file)
        
        
        for k = 1:length(fifFiles)
            fifFilePath = fullfile(folderName, fifFiles(k).name);
            allFifFiles{end+1} = fifFilePath;  %%#ok<AGROW>
            fprintf('[%d] %s\n', length(allFifFiles), fifFilePath);
        end
    end
end



% Prompt user to select a file
selectedFileIndex = input('\nEnter the file number to load: '); %1:100

% Check valid index
% if selectedFileIndex < 1 || selectedFileIndex > length(allFifFiles)
%     error('Invalid selection.');
% end

% filename = allFifFiles{selectedFileIndex};
% fprintf('\nSelected file: %s\n', filename);


clc
save_folder = '/data/MEG/Research/SpikeDectection/Spike_times/';  % Spike_times %  Clean_Spike_times
if ~exist(save_folder, 'dir')
    mkdir(save_folder);
end

%% Prepration
clc

for i=1:length(selectedFileIndex)
    
    
    filename = allFifFiles{selectedFileIndex(i)};
    [filepath,name,ext] = fileparts(filename);
    [filepath2,fname,ext2] = fileparts(filepath);
    %     tkz = tokenize(name,'_'); sub_ID = tkz{1}, '_', tkz{2}, tkz{}
    disp([num2str(i), '/', num2str(length(allFifFiles)), ' -- Analysing ', fname, ])
    sub_save_folder = fullfile(save_folder,fname);
    savefile = fullfile(save_folder, [name '_spk.eve']);  % .eve     % Spikes_schoemann_virginia
    
    %% ADD EXIST to here
    %     if ~exist(filename,'file')
    
    %% Spike detection
    ask = [];
    
    %     clc
    disp('Select modality (MEG:1, EEG:2)')
    %     ask.modsel = input('');
    ask.modsel = 1;
    
    %%
    switch ask.modsel
        case 1
            cfg = []; cfg.layout = 'neuromag306mag.lay'; lay = ft_prepare_layout(cfg);
            
            cfg = []; cfg.dataset = filename;  %
            %         cfg.channel = {'megmag', 'meggrad','eog'};
            cfg.channel = {'meg','eog'};
            
            raw_data = ft_preprocessing(cfg);
            modal = 'meg*'; savemodal = 'meg';
            cutoff_val = 10;
        case 2
            
            load('neuromag_21_2.mat'); % eeg-layout
            cfg = []; cfg.layout = lay_21_neuromag2.lay ; lay = ft_prepare_layout(cfg);
            
            cfg = []; cfg.dataset = filename; cfg.channel = {'eeg', 'eog'};
            cfg.reref = 'yes'; cfg.refmethod = 'avg'; cfg.refchannel = 'all';
            raw_data = ft_preprocessing(cfg);
            modal = 'eeg*'; savemodal = 'eeg';
            cutoff_val = 5;
    end
    
    cfg = [];
    cfg.resamplefs = 200; % 250
    rsm_data = ft_resampledata(cfg, raw_data);
    %     rsm_data = raw_data;
    
    %%
    cfg = []; cfg.toilim = [rsm_data.time{:}(1*rsm_data.fsample),rsm_data.time{:}(end-1*rsm_data.fsample)];
    trm_data = ft_redefinetrial(cfg,rsm_data); %trimming data
    
    %%
    cfg = [];
    cfg.channel = modal;
    cln_data = ft_selectdata(cfg,trm_data);
    cln_data_full = rsm_data;
       
    %%
    data_in=cln_data.trial{1};% electrodesXtimesamples
    %Scale amplitudes to microvolts and femtotesla
    
    switch savemodal
        case 'eeg'
            data_in=data_in*10^7;% raw data in units of 0.1 microvolts?
        case 'meg'
            data_in=data_in*10^13;% raw data in units of 0.1 picotesla?
    end
    chlabels=cln_data.label;
    
    %%
    isMag  = endsWith(chlabels,'1');
    isGrad  = endsWith(chlabels,'2') | endsWith(chlabels,'3');
    
    mMAG  = median(abs(data_in(isMag ,:)), 2, 'omitnan');   % single value
    mGRAD = median(abs(data_in(isGrad,:)), 2, 'omitnan');
    
    fprintf('Median amp Mag:  %.2f fT | Grad: %.2f fT/cm\n', mMAG, mGRAD);
    
    data_in_norm = data_in;
    % Expand to time-dimension with bsxfun / automatic broadcasting
    data_in_norm(isMag ,:) = data_in_norm(isMag ,:) ./ mMAG;
    data_in_norm(isGrad,:) = data_in_norm(isGrad,:) ./ mGRAD;
    
    
    %%
    addpath('/data/MEG/Research/SpikeDectection/Scripts/manoj')
    
    % Choose parameters of the detection
    cfg = [];
    cfg.dtype = savemodal;
    cfg.fs = cln_data.fsample;
    cfg.spikeband = [8 50]; % [2 50]cutoff_val
    cfg.statswin = 2;%seconds over which local amlitude stats are estimated
    cfg.zthresh = 7;   % 3.5 % 3.8
    cfg.minterval = 0.03;% Seconds to skip ahead after any spike detection
    cfg.revspikes = 0;% if 1 visually review each detected spike
    cfg.statswinType='global';%choose between 'global' or 'local'
    
    disp(['1) spikeband:',num2str(cfg.spikeband)])
    disp(['2) statswin:',num2str(cfg.statswin)])
    disp(['3) zthresh:', num2str(cfg.zthresh)])
    disp(['4) minterval:',num2str(cfg.minterval)])
    disp(['5) revspikes:',num2str(cfg.revspikes)])
    disp('Settings are OK, Yes=y, No:no (change it): ');
    %     ask.setchage  = input('','s');
    ask.setchage = 'y';
    
    [chspikes,allspikes] = detMEGspikes_MR1(data_in_norm,chlabels,cfg);
%     [chspikes2,allspikes2] = detMEGspikes_VY(data_in_norm,chlabels,cfg);
    
    %% Export to .eve for mbrowse tool
    
    
    %%
    TT = cln_data.time{1};
    
    time_onsets = TT(allspikes);
    
    disp(time_onsets')
    
    %%
    
    dd = diff(time_onsets);
    idx = find(dd > 0.1);
    time_onsets_new = time_onsets(idx);
    %     time_onsets_new = time_onsets;
    
    %%
    hdr = ft_read_header(filename);
    fs = hdr.orig.sfreq;
    first_samp = double(hdr.orig.raw.first_samp);
    
    
    % l = srt_time_occur(1:nspike);
    
    %savefile  = fullfile(save_folder,'abt_marisa_Run02.eve');
    
    
    % textfile = ['event/',savefile];
    fid=fopen(savefile,'w');
    event = [first_samp, first_samp/fs, 0, 0];
    fprintf(fid, '%d\t', event); % marker value
    fprintf(fid,'%6s %12s\n','test');
    for j=1:length(time_onsets_new)
        event(j+1,1) = round(time_onsets_new(j)*fs) + event(1,1);
        event(j+1,2) = time_onsets_new(j) + event(1,2);
        event(j+1,3) = 0;
        event(j+1,4) = 5555;
        fprintf(fid,'\n');
        fprintf(fid, '%d\t', event(j+1,:)); % marker value
        %     fprintf(fid,'%6s %12s\n','wideband');
    end
    fclose(fid);true
    
    
    command =['mbrowse ', filename];
    system(command)
    
    
    %    else,
    %        break
    % end
end