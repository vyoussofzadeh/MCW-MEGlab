% clear SpikeScout_Prepare_Run_C
% rehash path
% 
% poolDir = '/MEG_data/AHW_SpikeAnalysis/Processed/ClinicalMarkedSpikes/BDIP_20261103_152842';
% 
% referenceFile = fullfile(poolDir, ...
%     'dataset_ManojPlusClinical_bp1_70_notch59_61_20261103_155918.mat');
% outFile = fullfile(poolDir, ...
%     'dataset_ManojPlusClinical_bp5_50_notch59_61_paired.mat');
% 
% R = Step13b_Rebuild_ManojPlusClinical_Paired5to50(referenceFile, outFile, true);
% 
% %%
% R = Step13b_Rebuild_ManojPlusClinical_Paired5to50(referenceFile, outFile, false);

%% building from 5-50 data

clear Step13b_Rebuild_ManojPlusClinical_Paired5to50
rehash path

poolDir = '/MEG_data/AHW_SpikeAnalysis/Processed/ClinicalMarkedSpikes/BDIP_20261103_152842';

referenceFile = fullfile(poolDir, ...
    'dataset_ManojPlusClinical_bp1_70_notch59_61_20261103_155918.mat');
outFile = fullfile(poolDir, ...
    'dataset_ManojPlusClinical_bp5_50_noNotch_paired2.mat');

R = Step13b_Rebuild_ManojPlusClinical_Paired5to50( ...
    referenceFile, outFile, false);