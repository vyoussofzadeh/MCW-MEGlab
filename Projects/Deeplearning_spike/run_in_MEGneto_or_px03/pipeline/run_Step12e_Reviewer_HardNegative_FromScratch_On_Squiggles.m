%% run_Step12e_Reviewer_HardNegative_FromScratch_On_Squiggles.m
% Train a fresh reviewer CNN using accepted detector candidates as spikes
% and reviewer-rejected detector candidates as hard no-spike examples.
%
% This experiment is intentionally separate from the earlier Step12a
% reviewer dataset, whose negative class was randomly sampled background.
%
% Required cross-reviewer policy in the corrected dataset:
%   accepted by ANY reviewer -> spike (1)
%   rejected by ALL available reviewers -> hard no-spike (0)
% A candidate cannot appear in both classes.

clc;
clear functions;

thisDir = fileparts(mfilename('fullpath'));
addpath(thisDir, '-begin');

%% Locate the hard-negative dataset
datasetCandidates = {
    '/data/MEG/Research/SpikeDetection/DL_model/dataset_DL_ready_candidateRejected_unionAccepted_win_m250_p500_bp5_50.mat'
    '/MEG_data/AHW_SpikeAnalysis/Processed/Spike-NoSpike_Mat_files_candidateRejected/dataset_DL_ready_candidateRejected_unionAccepted_win_m250_p500_bp5_50.mat'
    };

reviewerDatasetFile = "";
for k = 1:numel(datasetCandidates)
    if isfile(datasetCandidates{k})
        reviewerDatasetFile = string(datasetCandidates{k});
        break;
    end
end
assert(reviewerDatasetFile ~= "", ...
    ['Could not find the corrected union-positive candidate-rejected ', ...
    'reviewer dataset. Run Step4_Build_Spk_NoSpk_ver4_unionAccepted_bp.m ', ...
    'and copy its MAT file to Squiggles first.']);

%% Audit labels and subject separation before training
S = load(reviewerDatasetFile, ...
    'y_train', 'y_val', 'y_test', ...
    'subject_id_train', 'subject_id_val', 'subject_id_test', ...
    'consensus', 'Tsummary');

requiredVars = {'y_train','y_val','y_test', ...
    'subject_id_train','subject_id_val','subject_id_test'};
for k = 1:numel(requiredVars)
    assert(isfield(S, requiredVars{k}), ...
        'Dataset is missing required variable: %s', requiredVars{k});
end

assert(isfield(S, 'consensus') && isstruct(S.consensus) && ...
    isfield(S.consensus, 'crossReviewerPolicy'), ...
    ['Dataset does not contain the corrected crossReviewerPolicy audit ', ...
    'field. Refusing to train on the older dataset because it may contain ', ...
    'the same candidate in both classes.']);
expectedPolicy = ...
    "union-positive: accepted by any reviewer; negative only if no reviewer accepted";
assert(string(S.consensus.crossReviewerPolicy) == expectedPolicy, ...
    'Unexpected cross-reviewer label policy: %s', ...
    string(S.consensus.crossReviewerPolicy));

yTrain = double(S.y_train(:));
yVal = double(S.y_val(:));
yTest = double(S.y_test(:));
trainSubjects = unique(string(S.subject_id_train(:)));
valSubjects = unique(string(S.subject_id_val(:)));
testSubjects = unique(string(S.subject_id_test(:)));

assert(all(ismember(unique([yTrain; yVal; yTest]), [0 1])), ...
    'Labels must be binary: 1=accepted spike, 0=rejected candidate.');
assert(isempty(intersect(trainSubjects, valSubjects)), ...
    'Subject leakage detected between training and validation.');
assert(isempty(intersect(trainSubjects, testSubjects)), ...
    'Subject leakage detected between training and test.');
assert(isempty(intersect(valSubjects, testSubjects)), ...
    'Subject leakage detected between validation and test.');

fprintf('\nReviewer hard-negative dataset:\n%s\n', reviewerDatasetFile);
fprintf('Train: spike=%d | rejected candidate=%d | subjects=%d\n', ...
    sum(yTrain == 1), sum(yTrain == 0), numel(trainSubjects));
fprintf('Val:   spike=%d | rejected candidate=%d | subjects=%d\n', ...
    sum(yVal == 1), sum(yVal == 0), numel(valSubjects));
fprintf('Test:  spike=%d | rejected candidate=%d | subjects=%d\n', ...
    sum(yTest == 1), sum(yTest == 0), numel(testSubjects));
fprintf('Label policy: %s\n', string(S.consensus.crossReviewerPolicy));
if isfield(S.consensus, 'nRejectedRemovedByUnionFilter')
    fprintf('Rejected copies removed because another reviewer accepted: %d\n', ...
        S.consensus.nRejectedRemovedByUnionFilter);
end

%% Train from randomly initialized weights
opts = struct();
opts.reviewerDatasetFile = char(reviewerDatasetFile);
opts.architectureModelFile = ...
    '/data/MEG/Research/SpikeDetection/DL_model/Step5_lowmem_CNN1D_bp5_50_m250_p500_20260604_134703.mat';
opts.outModel = ...
    '/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500/Step12e_model_reviewer_hardnegative_unionAccepted_fromscratch.mat';

% These fields are saved inside the model through opts for methods/audit use.
opts.positiveLabelDefinition = ...
    'threshold-detector candidate accepted by at least one available reviewer';
opts.negativeLabelDefinition = ...
    'threshold-detector candidate rejected by every available reviewer';
opts.crossReviewerPolicy = char(expectedPolicy);

opts.numEpochs = 40;
opts.miniBatchSize = 32;
opts.learnRate = 1e-4;
opts.rngSeed = 20261023;

% Balance only the training batches. Validation and test retain their
% observed accepted/rejected-candidate proportions.
opts.balanceReviewerTrainClasses = true;
opts.reviewerSpikeWeight = 1.0;
opts.reviewerNoSpikeWeight = 1.0;

% Clean reviewer-only experiment: no weak-label replay and no augmentation.
opts.useReplay = false;
opts.usePolarityAugmentation = false;
opts.bestMetric = 'valloss';
opts.maxAllowedValAccDrop = 0.020;
opts.loadReviewerTrainToMemory = true;

results = Step12e_Train_Reviewer_Supervised_CNN_FromScratch(opts);

fprintf('\nSaved hard-negative reviewer model:\n%s\n', opts.outModel);
fprintf(['Do not use the old random-background Step12c summary as the primary ', ...
    'evaluation for this model. Use the candidate-rejected test split.\n']);
