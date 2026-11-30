%% Step5b_Copy_ManojOnly_Training_Code_To_Squiggles.m
% Copy the Manoj-only launcher and its training function to Squiggles.

clc;

sourceDir = ['/MEG_data/LAB_MEMBERS/Vahab/Github/MCW-MEGlab/', ...
    'MCW_MEGlab_git/Projects/Deeplearning_spike'];
sourceFiles = {
    fullfile(sourceDir, ...
    'run_Step12e_Reviewer_HardNegative_ManojOnly_FromScratch_On_Squiggles.m')
    fullfile(sourceDir, ...
    'Step12e_Train_Reviewer_Supervised_CNN_FromScratch.m')
    fullfile(sourceDir, ...
    'Step12f_Compare_ReviewerCNN_vs_ManojHardNegative.m')
    };

destination = ['vyoussofzadeh@squiggles.rcc.mcw.edu:', ...
    '/data/MEG/Research/SpikeDetection/DL_model/'];

for ii = 1:numel(sourceFiles)
    assert(isfile(sourceFiles{ii}), ...
        'Training code file not found: %s', sourceFiles{ii});
    fprintf('Copying:\n%s\n-> %s\n', sourceFiles{ii}, destination);
    command = sprintf('scp -C "%s" "%s"', ...
        sourceFiles{ii}, destination);
    [status, msg] = system(command);
    if status ~= 0
        error('Code copy failed (status %d):\n%s', status, msg);
    end
end

fprintf('Manoj-only training code copied successfully.\n');
