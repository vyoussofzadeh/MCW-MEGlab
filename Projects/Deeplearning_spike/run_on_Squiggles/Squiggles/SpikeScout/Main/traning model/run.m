% cvCodeDir = uigetdir(pwd, 'Select the Pooled_Transient_CV code folder');
% assert(~isequal(cvCodeDir, 0), 'No folder selected.');
% addpath(cvCodeDir, '-begin');
% 
% clear run_Step14m_Train_Final_Pooled_Transient_C
% rehash path
% modelFile = run_Step14m_Train_Final_Pooled_Transient_C([], [], cvCodeDir);


%% 1-70 Hz
trainDir = ['/data/MEG/Vahab/Github/MCW_MEGlab/MCW_MEGlab_git/' ...
    'Projects/Deeplearning_spike/Squiggles/SpikeScout/Main/traning model'];
clear run_Step14m_Train_Final_Pooled_Transient_C
rehash path
modelFile = run_Step14m_Train_Final_Pooled_Transient_C([], [], trainDir);

%% 5-50 Hz
trainDir = ['/data/MEG/Vahab/Github/MCW_MEGlab/MCW_MEGlab_git/' ...
    'Projects/Deeplearning_spike/Squiggles/SpikeScout/Main/traning model'];

clear run_Step14m_Train_Final_Pooled_Transient_C
clear run_Step14n_Train_Final_Pooled_5to50_C
rehash path

% it looks for dataset_ManojPlusClinical_bp5_50_noNotch_paired2
modelFile5to50 = run_Step14n_Train_Final_Pooled_5to50_C([], trainDir);

%%
if exist('modelFile5to50', 'var') && isfile(modelFile5to50)
    disp(modelFile5to50)
    M = load(modelFile5to50, 'finalTrainingInfo');
    disp(M.finalTrainingInfo.Epochs)
end

%%
root = '/data/MEG/Research/SpikeDetection/DL_model';
cv5 = fullfile(root, 'cv_Pooled_Transient_bp5_50_noNotch_4Train_1Test');
model5 = fullfile(root, 'model_outputs_normalizationC', ...
    'Step14m_Pooled_Transient_All111_bp5_50_noNotch_SpikeScout_C.mat');

clear run_Step14m_Train_Final_Pooled_Transient_C
if ~isfile(model5)
    model5 = run_Step14m_Train_Final_Pooled_Transient_C(cv5, model5, trainDir);
end
disp(model5)