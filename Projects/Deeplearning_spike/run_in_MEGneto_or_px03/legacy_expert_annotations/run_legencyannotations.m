annotationDir = ...
    '/data/MEG/Research_studies/Epil_annotated_data/annotated_info';

outputDir = ...
    '/data/MEG/Research/SpikeDetection/DL_modeloutput/legacy_annotations';

modelFile = ...
    '/data/MEG/Research/SpikeDetection/DL_model/Step5_lowmem_CNN1D_bp5_50_m250_p500_20260604_134703.mat';

datasetFile = ...
    '/data/MEG/Research/SpikeDetection/DL_model/dataset_DL_ready_win_m250_p500_bp5_50.mat';

opts = struct();

% Adjust this mapping if the new location differs
opts.pathMapFrom = {'/MEG_data/'};
opts.pathMapTo   = {'/data/MEG/'};

% Enter complete subject IDs
opts.valSubjects = [
    "Validation_Subject1"
    "Validation_Subject2"
];

opts.testSubjects = [
    "LockedTest_Subject1"
    "LockedTest_Subject2"
];

% Anot.T_tint(:,1) is provisionally treated as the spike time
opts.timeMode = 'start';

% Do not add assumed negatives during the initial audit
opts.includeBackground = false;

% First create tables only
opts.createEpochs = false;

outputs = Step8i_Convert_Legacy_Annotations( ...
    annotationDir, outputDir, modelFile, datasetFile, opts);