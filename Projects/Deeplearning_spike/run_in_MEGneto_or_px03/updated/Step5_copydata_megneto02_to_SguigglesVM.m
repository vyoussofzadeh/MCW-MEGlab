
% command = 'scp -r /MEG_data/AHW_SpikeAnalysis/Processed/Spike-NoSpike_Mat_files_candidateRejected/dataset_DL_ready_win_m250_p500_bp5_50.mat vyoussofzadeh@squiggles.rcc.mcw.edu:/data/MEG/Research/SpikeDetection/DL_model';
% system(command)
clc

src = '/MEG_data/AHW_SpikeAnalysis/Processed/Spike-NoSpike_Mat_files_candidateRejected/dataset_DL_ready_candidateRejected_win_m250_p500_bp5_50.mat';
dst = 'vyoussofzadeh@squiggles.rcc.mcw.edu:/data/MEG/Research/SpikeDetection/DL_model/';

assert(isfile(src), 'Source file not found: %s', src)

command = sprintf('scp "%s" "%s"', src, dst);
[status,msg] = system(command);

system('hostname')
system('nslookup squiggles.rcc.mcw.edu')
system('ping -c 1 squiggles.rcc.mcw.edu')

disp(status)
disp(msg)



%%
src = '/MEG_data/AHW_SpikeAnalysis/Processed/Spike-NoSpike_Mat_files_candidateRejected/dataset_DL_ready_candidateRejected_win_m250_p500_bp5_50.mat';
dst = 'vyoussofzadeh@141.106.207.29:/data/MEG/Research/SpikeDetection/DL_model/';

assert(isfile(src), 'Source file not found: %s', src)

command = sprintf('scp -C "%s" "%s"', src, dst);
[status,msg] = system(command);

disp(status)
disp(msg)

%%
system('ssh-keygen -R 141.106.207.29')
system('ssh vyoussofzadeh@141.106.207.29 "hostname"')