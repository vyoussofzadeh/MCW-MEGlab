
/MEG_data/AHW_SpikeAnalysis/Processed/ClinicalMarkedSpikes/BDIP_20261103_152842/dataset_ManojSpikeVsBackground_bp1_70.mat




% Select the current C model bundle.
[f, p] = uigetfile('*.mat', 'Select the C model bundle');
assert(~isequal(f, 0), 'No model selected.');
modelFile = fullfile(p, f);

% Select the matching local training dataset.
[d, q] = uigetfile('*.mat', ...
    'Select dataset_ManojSpikeVsBackground_bp1_70.mat');
assert(~isequal(d, 0), 'No dataset selected.');
localDatasetFile = fullfile(q, d);

% Create a fresh bundle with the local dataset reference.
[~, stem] = fileparts(modelFile);
outFile = fullfile(p, ...
    [stem '_local_' datestr(now, 'yyyymmdd_HHMMSS') '.mat']);

SSmodelFile = Step12m_Add_NormalizationC_MetadataAliases( ...
    modelFile, outFile, localDatasetFile);

disp(SSmodelFile)