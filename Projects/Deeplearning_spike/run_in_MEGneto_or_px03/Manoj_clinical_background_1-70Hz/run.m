helpers = {'Step13p_Add_Background_ManojClinical_NormalizationC', ...
    'SpikeScout_Prepare_Run_C', 'SpikeScout_Epochs_C', ...
    'SpikeScout_NormalizationC', 'SpikeScout_Notch60_C'};

helperFiles = cellfun(@which, helpers, 'UniformOutput', false);
assert(all(~cellfun(@isempty, helperFiles)), 'An Experiment C helper is missing.');
helperDirs = unique(cellfun(@fileparts, helperFiles, 'UniformOutput', false));

ftRoot = '/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022';
restoredefaultpath
clear ft_defaults ft_hastoolbox ft_read_header
addpath(helperDirs{:});
addpath(ftRoot, '-begin');
ft_defaults;
ft_hastoolbox('mne', 1);
rehash path

which ft_read_header -all
which fiff_find_evoked -all

%%
outFolder = fileparts(bgOpts.outFile);
bgOpts.outFile = fullfile(outFolder, ...
    ['dataset_ManojPlusClinical_bp1_70_withBackground_' ...
     datestr(now, 'yyyymmdd_HHMMSS') '.mat']);

bgOpts.dryRun = false;
R = Step13p_Add_Background_ManojClinical_NormalizationC(bgOpts);
