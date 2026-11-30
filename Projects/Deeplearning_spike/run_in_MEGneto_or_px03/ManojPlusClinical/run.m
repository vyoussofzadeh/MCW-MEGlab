clear

% Check the interpreter used by default.
system('/usr/local/Anaconda/bin/python --version');

% Find Python 3 and verify the packages needed for pooling and QA.
[status, py3] = system('command -v python3');
assert(status == 0, 'Python 3 was not found on the MATLAB system path.');
opts.pythonExe = strtrim(py3);

[status, msg] = system(sprintf( ...
    '"%s" -c "import mne, h5py, numpy, matplotlib, scipy; print(''Dependencies OK'')"', ...
    opts.pythonExe));
disp(msg)
assert(status == 0, 'Point opts.pythonExe at a Python 3 environment with these packages.');

outDir = Step0b_Pool_Recent_Clinical_Marked_Spikes(opts);

%%

% clear, clc
% opts = struct('clinicalQCConfirmed', true);
% Step13b_Build_ManojPlusClinical_Dataset(opts);


% clear; clc
% clear functions
% rehash path
% 
% opts = struct('clinicalQCConfirmed', true);
% R = Step13b_Build_ManojPlusClinical_Dataset(opts);
% disp(R.outFile)

cd(['/MEG_data/LAB_MEMBERS/Vahab/Github/MCW-MEGlab/' ...
    'MCW_MEGlab_git/Projects/Deeplearning_spike/MEGneto'])

clear functions
rehash path

builderFile = which('Step13b_Build_ManojPlusClinical_Dataset');
disp(builderFile)

assert(contains(fileread(builderFile),'read_clinical_csv'), ...
    'Older builder loaded: %s', builderFile);

opts = struct('clinicalQCConfirmed', true);
R = Step13b_Build_ManojPlusClinical_Dataset(opts);


%%
rehash
buildResults = Step13b_Finalize_ManojPlusClinical_Dataset;
disp(buildResults.outFile)

%%
Step13d_Copy_ManojPlusClinical_To_Squiggles

%%
addpath('/MEG_data/LAB_MEMBERS/Vahab/Github/MCW-MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/MEGneto')
Step13d_Copy_ManojPlusClinical_To_Squiggles(struct('codeOnly',true))

%%
