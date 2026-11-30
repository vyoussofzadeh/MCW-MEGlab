%%
clc
clear Step13b_Rebuild_ManojPlusClinical_Paired5to50
rehash path

ftRoot = '/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022';
restoredefaultpath
clear ft_defaults ft_hastoolbox ft_read_header
% addpath(helperDirs{:});
addpath(ftRoot, '-begin');
ft_defaults;
ft_hastoolbox('mne', 1);
rehash path

addpath('/MEG_data/LAB_MEMBERS/Vahab/Github/MCW-MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/MEGneto')

poolDir = '/MEG_data/AHW_SpikeAnalysis/Processed/ClinicalMarkedSpikes/BDIP_20261103_152842';

referenceFile = fullfile(poolDir, ...
    'dataset_ManojPlusClinical_bp1_70_withBackground_20261104_112710.mat');
outFile = fullfile(poolDir, ...
    'dataset_ManojPlusClinical_bp5_50_noNotch_withBackground_paired.mat');

assert(isfile(referenceFile), 'Full reference dataset not found: %s', referenceFile);

R = Step13b_Rebuild_ManojPlusClinical_Paired5to50(referenceFile, outFile, true);
assert(R.nTrain == 10934 && R.nBackgroundTrain == 1855 && ...
       R.nVal == 1228 && R.nTest == 1151, 'Unexpected paired counts.');

R = Step13b_Rebuild_ManojPlusClinical_Paired5to50(referenceFile, outFile, false);

