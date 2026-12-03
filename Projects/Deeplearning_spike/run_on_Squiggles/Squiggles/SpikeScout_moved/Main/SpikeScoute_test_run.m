ssDir = ['/data/MEG/Vahab/Github/MCW_MEGlab/MCW_MEGlab_git/' ...
    'Projects/Deeplearning_spike/Squiggles/SpikeScout'];
addpath(ssDir, '-begin');

if exist('ft_preprocessing', 'file') ~= 2
    addpath(fullfile(ssDir, 'fieldtrip_compile', 'fieldtrip_2022'));
    ft_defaults
end

modelFile = ['/data/MEG/Research/SpikeDetection/DL_model/' ...
    'cv_Pooled_Transient_4Train_1Test/fold_02/model.mat'];
assert(isfile(modelFile), 'Patient-level fold 2 model was not found.');

[f, p] = uigetfile('*.fif', 'Select one MEG recording');
assert(~isequal(f, 0), 'No FIF selected.');
rawFile = fullfile(p, f);

outDir = fullfile('/data/MEG/Research/SpikeDetection/DL_modeloutput', ...
    ['patient_cv_fold01_pilot_' datestr(now, 'yyyymmdd_HHMMSS')]);

opts = struct('detectorMode', 'dl', 'probThreshold', 0.50, ...
    'scanStrideSec', 0.025, 'minSeparationSec', 0.150);

outMat = Run_Model_On_One_Raw(rawFile, modelFile, outDir, opts);


%%
S = load(outMat, 'Tfull');
fprintf('%d candidates after merging\n', height(S.Tfull));

if ~isempty(S.Tfull)
    [reviewDir, stem, ext] = fileparts(outMat);
    Interactive_Review_Completed_Model_Events([stem ext], reviewDir);
end