%% Fine-tune the epoch-2 Manoj model using the Step13b augmented dataset.
clc;
clear;
launcherFile = mfilename('fullpath');
trainerFile = locate_clinical_trainer(launcherFile);
fprintf('Launcher:\n%s\n',launcherFile);
clinicalTrainingResults = run_colocated_trainer(fileparts(trainerFile));
disp(clinicalTrainingResults);
fprintf('\nNext run: Step13e_Compare_Manoj_vs_ClinicalFineTune\n');

function trainerFile = locate_clinical_trainer(launcherFile)
trainerName = 'Step13c_FineTune_ManojPlusClinical_CNN.m';
launcherDir = fileparts(launcherFile);
if isempty(launcherDir), launcherDir = pwd; end
candidates = {fullfile(launcherDir,trainerName)};
if ~ispc
    candidates{end+1} = fullfile('/data/MEG/Research/SpikeDetection/DL_model',trainerName);
end
onPath = which('Step13c_FineTune_ManojPlusClinical_CNN');
if ~isempty(onPath), candidates{end+1} = onPath; end
candidates = unique(candidates,'stable');
diagnostics = cell(numel(candidates),1);
for ii = 1:numel(candidates)
    file = candidates{ii};
    if exist(file,'file')~=2
        diagnostics{ii} = sprintf('MISSING: %s',file);
        continue;
    end
    try
        source = fileread(file);
    catch ME
        diagnostics{ii} = sprintf('UNREADABLE: %s (%s)',file,ME.message);
        continue;
    end
    if isempty(strfind(source,'clinical_finetune_pretrained_baseline_v1')) %#ok<STREMP>
        diagnostics{ii} = sprintf('OUTDATED: %s (clinical fine-tuning version marker missing)',file);
        continue;
    end
    trainerFile = file;
    fprintf('Compatible clinical trainer found:\n%s\n',trainerFile);
    return;
end
error('Step13c:ClinicalTrainerUnavailable', ...
    ['No compatible clinical fine-tuner was found. Checked:\n%s\n\n' ...
    'On MEGneto, copy the code only:\n' ...
    '  Step13d_Copy_ManojPlusClinical_To_Squiggles(struct(''codeOnly'',true))\n' ...
    'Then on Squiggles run the launcher from /data/MEG/Research/SpikeDetection/DL_model.'], ...
    strjoin(diagnostics,sprintf('\n')));
end

function results = run_colocated_trainer(trainerDir)
previousDir = pwd;
restoreDir = onCleanup(@() cd(previousDir)); %#ok<NASGU>
cd(trainerDir);
clear Step13c_FineTune_ManojPlusClinical_CNN
rehash;
fprintf('Clinical fine-tuner:\n%s\n',which('Step13c_FineTune_ManojPlusClinical_CNN'));
results = Step13c_FineTune_ManojPlusClinical_CNN;
end
