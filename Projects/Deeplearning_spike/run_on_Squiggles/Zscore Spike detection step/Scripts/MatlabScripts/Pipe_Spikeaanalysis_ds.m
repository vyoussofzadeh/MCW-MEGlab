clear, clc
restoredefaultpath

% Batch spike detection (tidied)
% Requires FieldTrip and detMEGspikes_MR3 on path.
% Update: 08/29/25, tidied up the org script

%% --- FieldTrip setup ---
if ~exist('ft_freqanalysis','file')
    ft_path = '/opt/matlab_toolboxes/ft_packages/Stable_version/fieldtrip-master';
    addpath(ft_path); ft_defaults;
end

%% --- Paths ---
basePath  = '/data/MEG/Research/SpikeDetection';
saveRoot  = fullfile(basePath, 'Spike_times'); % or 'Clean_Spike_times'
if ~exist(saveRoot, 'dir'), mkdir(saveRoot); end

%% --- Collect FIF files ---
folders = dir(fullfile(basePath, 'tsss*'));
allFifFiles = {};
for i = 1:numel(folders)
    if folders(i).isdir
        folderName = fullfile(basePath, folders(i).name);
        fifFiles   = dir(fullfile(folderName, '*Clean_raw_DS.fif')); % pattern
        for k = 1:numel(fifFiles)
            allFifFiles{end+1} = fullfile(folderName, fifFiles(k).name); 
            fprintf('[%03d] %s\n', numel(allFifFiles), allFifFiles{end});
        end
    end
end
if isempty(allFifFiles)
    error('No FIF files found under %s', basePath);
end

%% --- Select file(s) to process ---
selectedFileIndex = input('\nEnter file number(s) to load (e.g., 1 or [1 3 5]): ');
if isempty(selectedFileIndex)
    error('No selection made.');
end

%% --- Default detection parameters (adjust here) ---
detcfg = struct();
detcfg.modsel       = 1;        % 1=MEG, 2=EEG
detcfg.spikeband    = [5 50];
detcfg.statswin     = 2;        % seconds
detcfg.zthresh      = 5;        % z threshold
detcfg.minterval    = 0.2;      % seconds minimum interval between spikes
detcfg.revspikes    = 0;        % 1 to visually review
detcfg.statswinType = 'global'; % 'global' or 'local'
detcfg.dtype = 'meg'; % 'global' or 'local'

%% --- Add detector path ---
addpath('/data/MEG/Research/SpikeDetection/Scripts/manoj');

%% --- Process selection ---
for idx = 1:numel(selectedFileIndex)
    try
        fileIdx  = selectedFileIndex(idx);
        filename = allFifFiles{fileIdx};
        [folderRec, name, ~] = fileparts(filename);
        [~, subdir] = fileparts(folderRec);

        fprintf('\n[%d/%d] Analyzing %s ...\n', idx, numel(selectedFileIndex), name);

        % Output folder per recording directory
%         subSave = fullfile(saveRoot, subdir);
        subSave = fullfile(saveRoot);
        if ~exist(subSave, 'dir'), mkdir(subSave); end
        savefile = fullfile(subSave, [name '_spk_DS.eve']);

        if exist(savefile, 'file')
            fprintf('   Output exists, skipping: %s\n', savefile);
            continue;
        end

        %% --- Load raw data ---
        switch detcfg.modsel
            case 1 % MEG
                cfg = [];
                cfg.dataset = filename;
                cfg.channel = {'meg','eog'};
                raw = ft_preprocessing(cfg);
                savemodal = 'meg';
            case 2 % EEG
                cfg = [];
                cfg.dataset    = filename;
                cfg.channel    = {'eeg','eog'};
                cfg.reref      = 'yes';
                cfg.refmethod  = 'avg';
                cfg.refchannel = 'all';
                raw = ft_preprocessing(cfg);
                savemodal = 'eeg';
            otherwise
                error('Unknown modality selection: %d', detcfg.modsel);
        end

        data_in  = raw.trial{1};     % channels x time
        chlabels = raw.label(:);
        fs       = raw.fsample;

        %% --- Scale to convenient units ---
        switch savemodal
            case 'eeg'
                scaleFactor = 1e7;   % V -> ~microvolts scale (legacy)
            case 'meg'
                scaleFactor = 1e15;  % T -> fT
        end
        data_in = data_in * scaleFactor;

        %% --- Normalize per channel type (MEG only) ---
        data_norm = [];
        if strcmp(savemodal, 'meg')
            % Avoid mislabeling EOG: restrict to labels starting with 'MEG'
            isMEG  = startsWith(chlabels, 'MEG'); 
            
            data_in_meg = data_in(isMEG,:);
            chlabels = chlabels(isMEG);
            
            isMag  = endsWith(chlabels, '1');
            isGrad = (endsWith(chlabels, '2') | endsWith(chlabels, '3'));

            % Robust per-channel median over time
            mMAG_chan  = median(abs(data_in_meg(isMag ,:)), 2, 'omitnan'); % [nMAG x 1]
            mGRAD_chan = median(abs(data_in_meg(isGrad,:)), 2, 'omitnan'); % [nGRAD x 1]
            mMAG_chan (mMAG_chan == 0)  = 1;
            mGRAD_chan(mGRAD_chan == 0) = 1;

            % Normalize MAG and GRAD separately
            data_norm(isMag ,:) = data_in_meg(isMag ,:) ./ mMAG_chan;
            data_norm(isGrad,:) = data_in_meg(isGrad,:) ./ mGRAD_chan;

            % Log typical amplitudes (pre-normalization)
            mMAG_all  = median(abs(data_in_meg(isMag ,:)), 'all', 'omitnan');
            mGRAD_all = median(abs(data_in_meg(isGrad,:)), 'all', 'omitnan');
            fprintf('   Median amplitude (pre-norm): Mag %.2f fT, Grad %.2f fT/cm\n', mMAG_all, mGRAD_all);
        end

        %% --- Run detector ---
        cfgdet              = struct();
        cfgdet.dtype        = savemodal;
        cfgdet.fs           = fs;
        cfgdet.spikeband    = detcfg.spikeband;
        cfgdet.statswin     = detcfg.statswin;
        cfgdet.zthresh      = detcfg.zthresh;
        cfgdet.minterval    = detcfg.minterval;
        cfgdet.revspikes    = detcfg.revspikes;
        cfgdet.statswinType = detcfg.statswinType;

        [chspikes, allspikes] = detMEGspikes_MR3(data_norm, chlabels, cfgdet); 
        if isempty(allspikes)
            fprintf('   No spikes detected.\n');
            continue;
        end

        %% --- Convert to seconds and enforce min separation ---
        TT = raw.time{1};
        time_onsets = TT(allspikes(:));
        disp(time_onsets')


        min_sep = max(0, cfgdet.minterval); % seconds
%         min_sep = 0; % seconds
        keep = diff(time_onsets) >= min_sep;
        time_onsets = time_onsets(keep);
        fprintf('   %d spike(s) after enforcing =%.0f ms separation.\n', numel(time_onsets), round(min_sep*1000));

        %% --- Write .eve for mbrowse ---
        hdr        = ft_read_header(filename);
        fs_hdr     = hdr.orig.sfreq;
        first_samp = double(hdr.orig.raw.first_samp);

        fid = fopen(savefile, 'w');
        assert(fid > 0, 'Cannot open %s for writing.', savefile);

        % Seed/header line (kept for compatibility with mbrowse)
        fprintf(fid, '%d\t%f\t%d\t%d\t%s\n', first_samp, first_samp/fs_hdr, 0, 0, 'test');

        % Events
        for j = 1:numel(time_onsets)
            samp  = floor(time_onsets(j) * fs_hdr) + first_samp;
            tsecs = time_onsets(j) + first_samp/fs_hdr;
            fprintf(fid, '%d\t%f\t%d\t%d\n', samp, tsecs, 0, 5555);
        end
        fclose(fid);
        fprintf('   Wrote %s\n', savefile);

        % Optional: open viewer
        % system(sprintf('mbrowse "%s" &', filename));

    catch ME
        warning('Failed on %s: %s', filename, ME.message);
        continue;
    end
end

