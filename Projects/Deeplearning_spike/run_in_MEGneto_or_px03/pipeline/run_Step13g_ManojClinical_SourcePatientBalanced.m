%% Fine-tune with exact 16 rejected + 8 Manoj spikes + 8 clinical spikes.
clc;
clear;
thisDir = fileparts(mfilename('fullpath'));
if isempty(thisDir), thisDir = pwd; end
trainerFile = fullfile(thisDir,'Step13c_FineTune_ManojPlusClinical_CNN.m');
validatorFile = fullfile(thisDir,'Step13g_Validate_SourcePatient_BatchPlan.m');
assert(isfile(trainerFile) && isfile(validatorFile), ...
    'Copy the updated trainer and plan validator beside this launcher using Step13d codeOnly. Expected:\n%s',trainerFile);
assert(~isempty(strfind(fileread(trainerFile),'source_patient_batch_plan_v1')), ...
    'This launcher requires the updated Step13c trainer with source/patient batch-plan support.');
opts = struct();
opts.batchPlanFile = fullfile('/data/MEG/Research/SpikeDetection/DL_model', ...
    'ManojPlusClinical_SourcePatient_BatchPlan_v1.mat');
if ~isfile(opts.batchPlanFile)
    opts.batchPlanFile = fullfile(thisDir,'ManojPlusClinical_SourcePatient_BatchPlan_v1.mat');
end
assert(isfile(opts.batchPlanFile),'Copy the source/patient batch plan using Step13d codeOnly first.');
opts.outModel = ['/data/MEG/Research/SpikeDetection/DL_modeloutput/', ...
    'model_outputs_gt75_bp5_50_m250_p500/', ...
    'Step13g_model_ManojPlusClinical_sourcePatientBalanced_SpikeScoutBundle.mat'];
fprintf('Balanced fine-tuning: start from the original trained Manoj checkpoint.\n');
balancedTrainingResults = run_balanced_trainer(thisDir,opts);
disp(balancedTrainingResults);
fprintf('\nNext run: Step13h_Compare_Manoj_vs_SourcePatientBalanced\n');

function results = run_balanced_trainer(codeDir,opts)
previousDir = pwd;
restoreDir = onCleanup(@() cd(previousDir)); %#ok<NASGU>
cd(codeDir);
clear Step13c_FineTune_ManojPlusClinical_CNN Step13g_Validate_SourcePatient_BatchPlan
rehash;
fprintf('Trainer:\n%s\n',which('Step13c_FineTune_ManojPlusClinical_CNN'));
results = Step13c_FineTune_ManojPlusClinical_CNN(opts);
end
