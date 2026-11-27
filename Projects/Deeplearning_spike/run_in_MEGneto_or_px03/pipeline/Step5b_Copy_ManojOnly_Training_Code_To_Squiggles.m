%% Step5b_Copy_ManojOnly_Training_Code_To_Squiggles.m
% Copy training and evaluation code from this helper's own folder.

clc;

sourceDir = fileparts(mfilename('fullpath'));
sourceFiles = {
    fullfile(sourceDir, ...
    'run_Step12e_Reviewer_HardNegative_ManojOnly_FromScratch_On_Squiggles.m')
    fullfile(sourceDir, ...
    'Step12e_Train_Reviewer_Supervised_CNN_FromScratch.m')
    fullfile(sourceDir, ...
    'Step12f_Compare_ReviewerCNN_vs_ManojHardNegative.m')
    fullfile(sourceDir, ...
    'Step12g_Create_ReviewerCNN_WeightedEnsemble.m')
    fullfile(sourceDir, ...
    'Step12h_Build_Manoj_MixedNegative_Dataset.m')
    fullfile(sourceDir, ...
    'Step12i_Train_Reviewer_MixedNegative_CNN.m')
    fullfile(sourceDir, ...
    'run_Step12i_Reviewer_MixedNegative_FromScratch_On_Squiggles.m')
    fullfile(sourceDir, ...
    'Step12j_Compare_HardNegative_vs_MixedNegative.m')
    };

destination = ['vyoussofzadeh@squiggles.rcc.mcw.edu:', ...
    '/data/MEG/Research/SpikeDetection/DL_model/'];

% Check all source files before transferring any of them. This catches
% incomplete or stale source folders before a partial deployment occurs.
fprintf('Copy helper source folder:\n%s\n',sourceDir);
for ii = 1:numel(sourceFiles)
    assert(isfile(sourceFiles{ii}), ...
        'Training code file not found: %s', sourceFiles{ii});
end
trainerSource = fullfile(sourceDir,'Step12i_Train_Reviewer_MixedNegative_CNN.m');
launcherSource = fullfile(sourceDir, ...
    'run_Step12i_Reviewer_MixedNegative_FromScratch_On_Squiggles.m');
assert(contains(fileread(trainerSource),'trained_epochs_only_v1'), ...
    'Source trainer lacks the checkpoint correction:\n%s',trainerSource);
assert(contains(fileread(launcherSource),'mixednegative_colocated_trainer_v1'), ...
    'Source launcher is outdated:\n%s',launcherSource);

for ii = 1:numel(sourceFiles)
    fprintf('Copying:\n%s\n-> %s\n', sourceFiles{ii}, destination);
    command = sprintf('scp -C "%s" "%s"', ...
        sourceFiles{ii}, destination);
    [status, msg] = system(command);
    if status ~= 0
        error('Code copy failed (status %d):\n%s', status, msg);
    end
end

fprintf('Manoj-only training code copied successfully.\n');
fprintf('On Squiggles, run the Step12i launcher from /data/MEG/Research/SpikeDetection/DL_model.\n');
