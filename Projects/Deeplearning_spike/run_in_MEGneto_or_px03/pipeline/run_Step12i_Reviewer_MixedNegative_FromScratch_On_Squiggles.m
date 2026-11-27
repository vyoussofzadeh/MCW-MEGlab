%% run_Step12i_Reviewer_MixedNegative_FromScratch_On_Squiggles.m
% Train a fresh reviewer CNN using Manoj spikes, Manoj-rejected candidates,
% and random-background epochs from Manoj training subjects.

clc;
clear;

datasetFile = ['/data/MEG/Research/SpikeDetection/DL_model/', ...
    'dataset_DL_ready_candidateRejected_ManojMixedNegatives_', ...
    'win_m250_p500_bp5_50.mat'];
assert(isfile(datasetFile), ...
    ['Mixed-negative dataset was not found. Run ', ...
    'Step12h_Build_Manoj_MixedNegative_Dataset first:\n%s'],datasetFile);

opts = struct();
opts.reviewerDatasetFile = datasetFile;
opts.outModel = ['/data/MEG/Research/SpikeDetection/DL_modeloutput/', ...
    'model_outputs_gt75_bp5_50_m250_p500/', ...
    'Step12i_model_reviewer_mixednegative_ManojOnly_fromscratch_checkpointfix.mat'];
opts.architectureModelFile = ['/data/MEG/Research/SpikeDetection/DL_model/', ...
    'Step5_lowmem_CNN1D_bp5_50_m250_p500_20260604_134703.mat'];
opts.numEpochs = 40;
opts.miniBatchSize = 32;
opts.learnRate = 1e-4;
opts.rngSeed = 20261027;
opts.usePolarityAugmentation = false;
opts.balanceReviewerTrainClasses = true;
opts.reviewerSpikeWeight = 1.0;
opts.reviewerNoSpikeWeight = 1.0;
opts.bestMetric = 'valloss';
opts.maxAllowedValAccDrop = Inf;   % select strictly by validation loss
opts.earlyStoppingPatience = 5;
opts.evaluateTestDuringTraining = false;
opts.loadReviewerTrainToMemory = true;

% mixednegative_colocated_trainer_v1
% Resolve the dedicated trainer relative to this launcher, rather than
% using any older Step12e function elsewhere on the MATLAB search path.
launcherDir = fileparts(mfilename('fullpath'));
trainerFile = fullfile(launcherDir,'Step12i_Train_Reviewer_MixedNegative_CNN.m');
if ~isfile(trainerFile) || ...
        ~contains(fileread(trainerFile),'trained_epochs_only_v1')
    error('Step12i:MissingCorrectedTrainer', ...
        ['The dedicated corrected trainer must be beside this launcher:\n%s\n', ...
        'Copy Step12i_Train_Reviewer_MixedNegative_CNN.m and this launcher ', ...
        'to the same Squiggles folder using the updated Step5b helper.'],trainerFile);
end

mixedTrainingResults = train_with_colocated_trainer(opts,launcherDir);

disp(mixedTrainingResults);
assert(mixedTrainingResults.bestEpoch>=1, ...
    'Training did not return a trained checkpoint.');
fprintf('\nNext run: Step12j_Compare_HardNegative_vs_MixedNegative\n');

function results = train_with_colocated_trainer(opts,trainerDir)
previousFolder = pwd;
restoreFolder = onCleanup(@() cd(previousFolder)); %#ok<NASGU>
% Current-folder precedence ensures that an unrelated path entry cannot
% replace the trainer that was transferred with the launcher.
cd(trainerDir);
clear Step12i_Train_Reviewer_MixedNegative_CNN
rehash;
trainerPath = which('Step12i_Train_Reviewer_MixedNegative_CNN');
expectedPath = fullfile(trainerDir,'Step12i_Train_Reviewer_MixedNegative_CNN.m');
if ispc
    matchesExpected = strcmpi(trainerPath,expectedPath);
else
    matchesExpected = strcmp(trainerPath,expectedPath);
end
if ~matchesExpected
    error('Step12i:TrainerPathMismatch', ...
        'Expected trainer:\n%s\nMATLAB resolved:\n%s',expectedPath,trainerPath);
end
fprintf('Using dedicated corrected trainer:\n%s\n',trainerPath);
results = Step12i_Train_Reviewer_MixedNegative_CNN(opts);
end
