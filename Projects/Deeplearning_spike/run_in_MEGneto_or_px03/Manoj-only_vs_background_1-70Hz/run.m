clear,

%% evaluation
poolDir = '/MEG_data/AHW_SpikeAnalysis/Processed/ClinicalMarkedSpikes/BDIP_20261103_152842';

evalOpts = struct();
evalOpts.datasetFile = fullfile(poolDir, ...
    'dataset_ManojPlusClinical_bp1_70_notch59_61_20261103_155918.mat');
evalOpts.allClinicalMarksFile = fullfile(poolDir, 'all_clinical_marks.csv');
evalOpts.outFile = fullfile(poolDir, 'eval_SpikeVsBackground_bp1_70.mat');

evalOpts.dryRun = false;
R = Step14a_Build_SpikeVsBackground_EvaluationC(evalOpts);

%%
poolDir = '/MEG_data/AHW_SpikeAnalysis/Processed/ClinicalMarkedSpikes/BDIP_20261103_152842';

buildOpts = struct();
buildOpts.manojDatasetFile = [ ...
    '/MEG_data/AHW_SpikeAnalysis/Processed/' ...
    'Spike-NoSpike_Mat_files_candidateRejected/' ...
    'dataset_Manoj_RunTypeRobust_bp1_70_notch59_61_20261102_183035.mat'];
buildOpts.evaluationFile = fullfile(poolDir, ...
    'eval_SpikeVsBackground_bp1_70.mat');
buildOpts.allClinicalMarksFile = fullfile(poolDir, 'all_clinical_marks.csv');
buildOpts.outFile = fullfile(poolDir, ...
    'dataset_ManojSpikeVsBackground_bp1_70.mat');

buildOpts.dryRun = false;
R = Step14c_Build_ManojSpikeBackground_TrainingC(buildOpts);