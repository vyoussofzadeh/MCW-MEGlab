pythonExe = fullfile(getenv('HOME'), '.conda', 'envs', ...
    'spikescout-pool', 'bin', 'python');

poolDir = Step0b_Pool_Recent_Clinical_Marked_Spikes(struct( ...
    'auditFile', A.AuditFile, ...
    'manojDatasetFile', baseline, ...
    'pythonExe', pythonExe, ...
    'outDir', fullfile(workDir, 'BDIP_expanded')));

%%
P = readtable(fullfile(poolDir, ...
    'pooled_clinical_spike_candidates_PENDING_QC.csv'), 'TextType', 'string');
eligible = ismember(lower(strtrim(string(P.candidate_for_training_after_qc))), ...
    ["1","true","yes"]);

fprintf('%d eligible windows across %d subjects\n', ...
    nnz(eligible), numel(unique(P.subject(eligible))));

%%
qaName = 'Step0c_Expand_Clinical_Onset_QA.py';
qaScript = fullfile(fileparts(helper), qaName);

if ~isfile(qaScript)
    qaScript = fullfile(workDir, qaName);
end
assert(isfile(qaScript), 'Copy the QA script into workDir first.');

cmd = sprintf('"%s" "%s" "%s" --helper "%s" --limit 90', ...
    pythonExe, qaScript, poolDir, helper);
system(cmd)

%%
qaDir = fullfile(poolDir, 'onset_QA_expanded_20261211_094958');
reviewFile = fullfile(qaDir, 'onset_QA_review_queue_reviewed.csv');

if ~isfile(reviewFile)
    copyfile(fullfile(qaDir, 'onset_QA_review_queue.csv'), reviewFile);
end

%%
disp(opts.reviewFile)
Q = readtable(opts.reviewFile, 'TextType', 'string');
isYes = @(x) ismember(lower(strtrim(string(x))), ["yes","true","1"]);

labelOK = isYes(Q.label_reviewed);
timingOK = isYes(Q.timing_alignment_reviewed);

fprintf('Label: %d | Timing: %d | Both: %d\n', ...
    nnz(labelOK), nnz(timingOK), nnz(labelOK & timingOK));

%%
Step0j_Review_Clinical_Onset_QA_C(reviewFile)

%% dry run extraction
poolFile = fullfile(poolDir, 'pooled_clinical_spike_candidates_PENDING_QC.csv');
P = readtable(poolFile, 'TextType', 'string');

eligible = ismember(lower(strtrim(string(P.candidate_for_training_after_qc))), ...
    ["1","true","yes"]);

plan = table(string(P.event_uid(eligible)), repmat("train", nnz(eligible), 1), ...
    'VariableNames', {'event_uid','clinical_split'});
planFile = fullfile(workDir, 'clinical_all_eligible_plan.csv');
writetable(plan, planFile);

opts = struct( ...
    'manojDatasetFile', baseline, ...
    'poolFile', poolFile, ...
    'planFile', planFile, ...
    'outFile', fullfile(workDir, 'ManojPlusClinical_AllEligible_bp1_70_notch59_61.mat'), ...
    'appendToCombined', true, ...
    'dryRun', true);

D = Step13b_Merge_ManojPlusClinical_NormalizationC(opts);
disp([D.nPlanned, D.nPlannedSubjects])

%%
opts.clinicalQCConfirmed = true;
opts.dryRun = false;
R = Step13b_Merge_ManojPlusClinical_NormalizationC(opts);

%%
% Command summary goes here
restoredefaultpath
% clear
clc

path_tools = '/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022';
ft_path = fullfile(path_tools);

addpath(ft_path);
ft_defaults

addpath('/MEG_data/LAB_MEMBERS/Vahab/Github/MCW-MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/run_in_MEGneto_or_px03/func')

%%
cd(workDir)
clear Step13b_Merge_ManojPlusClinical_NormalizationC
rehash path

runner = which('Step13b_Merge_ManojPlusClinical_NormalizationC');
disp(runner)
assert(~isempty(runner) && contains(fileread(runner), 'validate_checkpoint_plan'), ...
    'MATLAB is still resolving an older Step13b.');

opts.outFile = fullfile(workDir, ...
    'ManojPlusClinical_AllEligible_bp1_70_notch59_61_checkpointed.mat');

R = Step13b_Merge_ManojPlusClinical_NormalizationC(opts);


%%
cd(workDir)
clear SpikeScout_Prepare_Run_C
rehash path
which SpikeScout_Prepare_Run_C

opts.outFile = fullfile(workDir, ...
    'ManojPlusClinical_AllEligible_bp1_70_notch59_61_lowmem.mat');
R = Step13b_Merge_ManojPlusClinical_NormalizationC(opts);