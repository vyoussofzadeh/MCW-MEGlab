function modelFile = run_Step14n_Train_Final_Pooled_5to50_C(pairedDatasetFile, cvCodeDir, modelFile)
% Fit all original patient CV events with paired 5-50 Hz waveforms.
% Transfer the patient CV recipe and its median duration (5 epochs for 1-70 Hz).
if nargin < 1 || isempty(pairedDatasetFile)
    root = '/data/MEG/Research/SpikeDetection/DL_model';
    pairedDatasetFile = fullfile(root, 'dataset_ManojPlusClinical_bp5_50_noNotch_paired2.mat');
    if ~isfile(pairedDatasetFile)
        [file, folder] = uigetfile(fullfile(root,'*.mat'), ...
            'Select the paired 5-50 Hz dataset matching the original 111 patients');
        assert(~isequal(file,0), 'No paired dataset selected.');
        pairedDatasetFile = fullfile(folder,file);
    end
end
if nargin < 2 || isempty(cvCodeDir), cvCodeDir = fileparts(mfilename('fullpath')); end
if nargin < 3, modelFile = []; end
modelFile = run_Step14m_Train_Final_Pooled_Transient_C([], modelFile, cvCodeDir, pairedDatasetFile);
end
