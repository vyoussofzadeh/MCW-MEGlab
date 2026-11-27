%% Step5_Copy_UnionAccepted_Dataset_To_Squiggles.m
% Copy only the corrected union-positive hard-negative dataset to Squiggles.

clc;

src = ['/MEG_data/AHW_SpikeAnalysis/Processed/', ...
    'Spike-NoSpike_Mat_files_candidateRejected/', ...
    'dataset_DL_ready_candidateRejected_unionAccepted_', ...
    'win_m250_p500_bp5_50.mat'];
dst = ['vyoussofzadeh@squiggles.rcc.mcw.edu:', ...
    '/data/MEG/Research/SpikeDetection/DL_model/'];

assert(isfile(src), ...
    ['Corrected dataset not found:\n%s\nRun ', ...
    'Step4_Build_Spk_NoSpk_ver4_unionAccepted_bp.m first.'], src);

fprintf('Copying corrected hard-negative dataset:\n%s\n-> %s\n', src, dst);
command = sprintf('scp -C "%s" "%s"', src, dst);
[status, msg] = system(command);

if status ~= 0
    error('Dataset copy failed (status %d):\n%s', status, msg);
end

fprintf('Copy completed successfully.\n%s\n', msg);
