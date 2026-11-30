% SpikeScout audit v4.1: original metadata inventory + 44-subject model plan.
% Keep Pipe_meta_Audit4.m and META_Audit4_Inventory.m in this same folder.
% Change these paths if your clinical-server files are elsewhere.
scriptDir = fileparts(mfilename('fullpath'));
addpath(scriptDir,'-begin');
opts = struct();
opts.root = '/MEG_data/AHW_SpikeAnalysis/Processed/Spike-NoSpike_Mat_files';
opts.cohortDatasetFile = '/MEG_data/AHW_SpikeAnalysis/Processed/reviewer44_subjects.mat';
opts.expectedSubjectCount = 44;
opts.modelPlanFile = ['/MEG_data/AHW_SpikeAnalysis/Processed/reviewer_training/' ...
    'dataset_DL_ready_reviewer_supervised_plan.csv'];
outputs = Pipe_meta_Audit4(opts);
fprintf('\nPer-subject original metadata: %s\n',outputs.initialSubjectsCsv);
fprintf('Per-subject model epochs: %s\n',outputs.modelSubjectsCsv);
fprintf('Train/validation/test totals: %s\n',outputs.modelSplitsCsv);
% These tables can contain identifying subject IDs. Share aggregates only.
