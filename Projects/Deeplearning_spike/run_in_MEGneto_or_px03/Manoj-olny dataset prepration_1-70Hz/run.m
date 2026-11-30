fprintf('Reference dataset:\n%s\n',opts.splitDatasetFile);

L = readtable(opts.step1LogFile,'TextType','string');

addpath('/MEG_data/LAB_MEMBERS/Vahab/Github/MCW-MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/MEGneto')

%%
% clear Step4c_Build_Manoj_RunTypeRobust_Dataset
% clear SpikeScout_Manoj_EventPlan_C SpikeScout_Resolve_Patient_Splits_C
% rehash
% 
% opts.additionalPatientSplits = {
%     'buch_wendy',         'train'
%     'leitch_carlton',     'train'
%     'sharma_tarun',       'train'
%     'vermeulen_jennifer', 'train'
% };
% 
% result = Step4c_Build_Manoj_RunTypeRobust_Dataset(opts);

opts.outFile = '';
opts.preprocess.lineNoiseMethod = 'notch';
opts.preprocess.lineFrequency = 60;

result = Step4c_Build_Manoj_RunTypeRobust_Dataset(opts);
disp(result.outFile)
disp(result.preprocessSpec.lineNoiseMethod)


%%
oldFile = '/MEG_data/AHW_SpikeAnalysis/Processed/Spike-NoSpike_Mat_files_candidateRejected/dataset_Manoj_RunTypeRobust_bp1_70_20261102_161640.mat';
S = load(oldFile,'preprocessSpec');
disp(S.preprocessSpec)