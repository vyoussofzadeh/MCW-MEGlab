clc
clear

restoredefaultpath

% ft_path = '/data/MEG/meg_tools/fieldtrip/fieldtrip_2022';
ft_path = '/data/MEG/Vahab/Github/MCW_MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/SpikeScout/fieldtrip_compile/fieldtrip_2022';
% ft_path = '/data/MEG/Vahab/Github/MCW_MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/Squiggles/SpikeScout/fieldtrip_compile/fieldtrip-lite-20260924/fieldtrip-20260924';

addpath(ft_path);
ft_defaults
addpath('/data/MEG/Vahab/Github/MCW_MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/Squiggles/SpikeScout/Main');
% cd('/data/MEG/Vahab/Github/MCW_MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/Squiggles/compile/')

Run_Model_And_Review_Launcher

%% In Squiggles
cd('/data/MEG/Vahab/Github/MCW_MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/Squiggles/SpikeScout')

% modelFile = '/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500/Step8_model_feedback_round03_human_autofb_clean_plus_background_combined_finetuned.mat';
% modelFile = '/data/MEG/Research/SpikeDetection/DL_model/Step5_lowmem_CNN1D_bp5_50_m250_p500_20260604_134703.mat';

datasetFile = '/data/MEG/Research/SpikeDetection/DL_model/dataset_DL_ready_win_m250_p500_bp5_50.mat';
outModelFile = '/data/MEG/Vahab/Github/MCW_MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/Squiggles/compile/model/model.mat';

% outModelFile = '/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500/Step8_model_feedback_round03_human_autofb_clean_plus_background_combined_finetuned_SpikeScoutBundle.mat';

SpikeScout_Pack_Model_Metadata(modelFile, datasetFile, outModelFile);

%%
modelFile = ['/data/MEG/Research/SpikeDetection/DL_modeloutput/' ...
    'model_outputs_gt75_bp5_50_m250_p500/' ...
    'Step12e_model_reviewer_hardnegative_ManojOnly_fromscratch.mat'];

datasetFile = ['/data/MEG/Research/SpikeDetection/DL_model/' ...
    'dataset_DL_ready_candidateRejected_ManojOnly_win_m250_p500_bp5_50.mat'];

outModelFile = ['/data/MEG/Vahab/Github/MCW_MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/Squiggles/SpikeScout/compiled_model/model_candidateRejected_ManojOnly_win_m250_p500_bp5_50_103026.mat'];

outDir = fileparts(outModelFile);
if ~isfolder(outDir), mkdir(outDir); end

SpikeScout_Pack_Model_Metadata(modelFile, datasetFile, outModelFile);

%%
clc
clear

restoredefaultpath

ft_path = '/data/MEG/Vahab/Github/MCW_MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/Squiggles/SpikeScout/fieldtrip_compile/fieldtrip_2022';
addpath(ft_path);
ft_defaults

%%
% cd('/data/MEG/Vahab/Github/MCW_MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/Squiggles/SpikeScout')
% 
% mcc('-m', ...
%     'Run_Model_And_Review_Launcher.m', ...
%     'Run_Model_On_One_Raw.m', ...
%     'Run_Feature_Classifier_On_One_Raw.m', ...
%     'Run_Classic_Spike_Detector_On_One_Raw.m', ...
%     'SpikeScout_Compute_Epoch_Features.m', ...
%     'Interactive_Review_Completed_Model_Events.m', ...
%     'Batch_Compute_Automatic_Feedback.m', ...
%     '-o', 'SpikeScout', ...
%     '-a', ft_path);

% mcc -m Run_Model_And_Review_Launcher.m ...
%     Run_Model_On_One_Raw.m ...
%     Run_Feature_Classifier_On_One_Raw.m ...
%     Run_Classic_Spike_Detector_On_One_Raw.m ...
%     SpikeScout_Compute_Epoch_Features.m ...
%     Interactive_Review_Completed_Model_Events.m ...
%     Batch_Compute_Automatic_Feedback.m ...
%     -o SpikeScout ...
%     -a /tmp/fieldtrip_compile

% mcc -m Run_Model_And_Review_Launcher.m ...
%     Run_Model_On_One_Raw.m ...
%     Run_Classic_Spike_Detector_On_One_Raw.m ...
%     Interactive_Review_Completed_Model_Events.m ...
%     -o SpikeScout ...
%     -a /tmp/fieldtrip_compile

%%
cd('/data/MEG/Vahab/Github/MCW_MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/SpikeScout/Main')

appDir = pwd;
entry = fullfile(appDir, 'Run_Model_And_Review_Launcher.m');
assert(isfile(entry), 'Run this from the SpikeScout source directory.');

ftPath = '/data/MEG/Vahab/Github/MCW_MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/SpikeScout/fieldtrip_compile/fieldtrip_2022';
mnePath = fullfile(ftPath, 'external', 'mne');
assert(isfile(fullfile(ftPath, 'ft_defaults.m')), 'FieldTrip tree is missing.');
assert(isfile(fullfile(mnePath, 'fiff_find_evoked.m')), ...
    'The bundled FieldTrip tree is missing the MNE FIF reader helper.');

addpath(appDir, '-begin');
addpath(ftPath, '-begin');
ft_defaults
addpath(mnePath, '-begin');

codeFiles = {
    'Run_Model_On_One_Raw.m'
    'Run_Classic_Spike_Detector_On_One_Raw.m'
    'SpikeScout_Compute_Epoch_Features.m'
    'Interactive_Review_Completed_Model_Events.m'
    'SpikeScout_Review_Interval_Browser.m'
    'Batch_Compute_Automatic_Feedback.m'
    'SpikeScout_Prepare_Run_C.m'
    'SpikeScout_Epochs_C.m'
    'SpikeScout_NormalizationC.m'
    'SpikeScout_Notch60_C.m'
};
codeFiles = cellfun(@(f) fullfile(appDir, f), codeFiles, 'UniformOutput', false);
assert(all(cellfun(@isfile, codeFiles)), 'A listed SpikeScout source file is missing.');

if contains(fileread(entry), 'Run_Feature_Classifier_On_One_Raw')
    featureRunner = which('Run_Feature_Classifier_On_One_Raw');
    assert(~isempty(featureRunner), ...
        'This launcher requires Run_Feature_Classifier_On_One_Raw.m.');
    codeFiles{end+1} = featureRunner;
end

buildDir = fullfile(appDir, ['build_' datestr(now, 'yyyymmdd_HHMMSS')]);
mkdir(buildDir);

mcc('-m', entry, codeFiles{:}, ...
    '-o', 'SpikeScout', '-d', buildDir, ...
    '-a', ftPath, ...
    '-a', fullfile(appDir, 'Interactive_Review_Terminology.csv'));

disp(buildDir)

%%
how to run it on px03,

% ./run_SpikeScout.sh /path/to/matching/MATLAB_Runtime

%%
% Run this in terminal
rm -rf ~/.MathWorks/MatlabRuntimeCache/R2025b/SpikeS*
cd ('/data/MEG/Vahab/Github/MCW_MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/Squiggles/compile')
./run_SpikeScout.sh /usr/local/MATLAB/MATLAB_Runtime/R2025b/R2025b/

% on px03
/MEG_data/MEG_Tools/SpikeScout/072026/run_SpikeScout.sh /MEG_data/MEG_Tools/MATLAB_Runtime/R2025b

%% Windows

codeDir = '\\qcluster01\MCW\Departments\NEURO\NeuroUsers\vyoussofzadeh\Spk - DL\SpikeScout';
ftRoot = 'W:\MEG_Tools\fieldtrip\fieldtrip_2022';

addpath(ftRoot);
ft_defaults
addpath(fullfile(ftRoot,'external','mne'));

cd(codeDir)
addpath(codeDir,'-begin');
Run_Model_And_Review_Launcher


