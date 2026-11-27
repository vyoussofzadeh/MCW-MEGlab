%% Train a fresh CNN on the combined data with exact 16/8/8 batches.
clc;
clear;
thisDir = fileparts(mfilename('fullpath'));
if isempty(thisDir), thisDir = pwd; end
codeDir = locate_fresh_bundle(thisDir);
fprintf('Fresh launcher folder:\n%s\nSelected implementation folder:\n%s\n',thisDir,codeDir);
opts = struct('initializeFromScratch',true,'numEpochs',40, ...
    'learnRate',1e-4,'earlyStoppingPatience',6,'rngSeed',20261029);
planName = 'ManojPlusClinical_SourcePatient_BatchPlan_40Epochs_v1.mat';
opts.batchPlanFile = fullfile('/data/MEG/Research/SpikeDetection/DL_model',planName);
if ~isfile(opts.batchPlanFile), opts.batchPlanFile = fullfile(codeDir,planName); end
assert(isfile(opts.batchPlanFile),'Copy the new 40-epoch batch plan using Step13d codeOnly first.');
opts.outModel = ['/data/MEG/Research/SpikeDetection/DL_modeloutput/', ...
    'model_outputs_gt75_bp5_50_m250_p500/', ...
    'Step13i_model_ManojPlusClinical_fromscratch_SpikeScoutBundle.mat'];
freshTrainingResults = run_fresh_trainer(codeDir,opts);
disp(freshTrainingResults);
fprintf('\nNext run: Step13j_Compare_Manoj_vs_FreshCombined\n');

function codeDir = locate_fresh_bundle(launcherDir)
folders = {};
if ~ispc, folders{end+1} = '/data/MEG/Research/SpikeDetection/DL_model'; end
folders{end+1} = launcherDir;
onPath = which('Step13c_FineTune_ManojPlusClinical_CNN');
if ~isempty(onPath), folders{end+1} = fileparts(onPath); end
folders = unique(folders,'stable');
diagnostics = cell(numel(folders),1);
for ii = 1:numel(folders)
    trainer = fullfile(folders{ii},'Step13c_FineTune_ManojPlusClinical_CNN.m');
    validator = fullfile(folders{ii},'Step13g_Validate_SourcePatient_BatchPlan.m');
    if exist(trainer,'file')~=2
        diagnostics{ii} = sprintf('MISSING trainer: %s',trainer);
        continue;
    end
    source = fileread(trainer);
    if isempty(strfind(source,'clinical_fromscratch_trained_epochs_only_v1')) || ...
            isempty(strfind(source,'source_patient_batch_plan_v1')) %#ok<STREMP>
        diagnostics{ii} = sprintf('OUTDATED trainer: %s',trainer);
        continue;
    end
    if exist(validator,'file')~=2 || ...
            isempty(strfind(fileread(validator),'source_patient_batch_plan_v1')) %#ok<STREMP>
        diagnostics{ii} = sprintf('MISSING/OUTDATED validator: %s',validator);
        continue;
    end
    codeDir = folders{ii};
    return;
end
error('Step13i:FreshTrainerUnavailable', ...
    ['A compatible fresh-training bundle was not found. Checked:\n%s\n\n' ...
    'Run the updated Step13d codeOnly copy from the MEGneto PROJECT folder, ' ...
    'then run the launcher explicitly from /data/MEG/Research/SpikeDetection/DL_model.'], ...
    strjoin(diagnostics,sprintf('\n')));
end

function results = run_fresh_trainer(codeDir,opts)
previousDir = pwd;
restoreDir = onCleanup(@() cd(previousDir)); %#ok<NASGU>
cd(codeDir);
clear Step13c_FineTune_ManojPlusClinical_CNN Step13g_Validate_SourcePatient_BatchPlan
rehash;
fprintf('Fresh-training implementation:\n%s\n',which('Step13c_FineTune_ManojPlusClinical_CNN'));
results = Step13c_FineTune_ManojPlusClinical_CNN(opts);
end
