clc
addpath('/MEG_data/LAB_MEMBERS/Vahab/Github/MCW-MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/run_in_MEGneto_or_px03/func')

root = '/MEG_data/AHW_SpikeAnalysis/Processed/ClinicalMarkedSpikes';
workDir = fullfile(root, 'ExpandedClinical_20261210');

markFiles = {
    fullfile(root, 'BDIP_20261103_152842', 'all_clinical_marks.csv')
    fullfile(workDir, 'BDIP_expanded', 'all_clinical_marks.csv')
};

cols = {'raw_file','onset_local_seconds'};
marks = cell(size(markFiles));
for k = 1:numel(markFiles)
    io = detectImportOptions(markFiles{k}, 'TextType', 'string');
    io = setvartype(io, cols, 'string');
    io.SelectedVariableNames = cols;
    marks{k} = readtable(markFiles{k}, io);
end

allMarksFile = fullfile(workDir, 'all_clinical_marks_expanded.csv');
writetable(unique(vertcat(marks{:})), allMarksFile);

%%
mr3Queue = fullfile(workDir, 'clinical_mr3_review_queue_combined.csv');

if ~isfile(mr3Queue)
    mr3Queue = fullfile(workDir, 'MR3_native', ...
        'tp39f254fe_9e02_465d_aad0_604b55b83220', ...
        'clinical_mr3_review_queue.csv');
end

assert(isfile(mr3Queue), 'MR3 review queue CSV not found.');
disp(mr3Queue)

%%
dir(fullfile(workDir, 'ManojPlusClinical_AllEligible_bp1_70_notch59_61*.mat'))

%%
allMarksFile = fullfile(workDir, 'all_clinical_marks_expanded.csv');
T = readtable(allMarksFile, 'Delimiter', ',', ...
    'ReadVariableNames', true, 'TextType', 'string');
disp(T.Properties.VariableNames)

%%
cd(workDir)
clear Step0e_Prepare_Clinical_MR3_Review_C Step13q_Add_Reviewed_Clinical_NoSpike_C
rehash path


expandedFile = fullfile(workDir, ...
    'ManojPlusClinical_AllEligible_bp1_70_notch59_61_lowmem.mat');

N = Step0e_Prepare_Clinical_MR3_Review_C(struct( ...
    'datasetFile', expandedFile, ...
    'mr3ReviewFile', mr3Queue, ...
    'allClinicalMarksFile', allMarksFile, ...
    'referenceSubtraction', true, ...
    'outDir', workDir));

disp(N.Summary)
disp(N.ReferenceNegativeFile)

%%
negOpts = struct( ...
    'datasetFile', expandedFile, ...
    'allClinicalMarksFile', N.AllClinicalMarksFile, ...
    'referenceNegativeFile', N.ReferenceNegativeFile, ...
    'outFile', fullfile(workDir, ...
        'ManojPlusClinical_AllEligible_MR3Full_bp1_70_notch59_61.mat'), ...
    'dryRun', false);

Dneg = Step13q_Add_Reviewed_Clinical_NoSpike_C(negOpts);
disp(Dneg.nPlanned)

%% actual subject count
finalFile = negOpts.outFile;
D = load(finalFile, 'subject_id_train', 'subject_id_val', 'subject_id_test');

ids = [string(D.subject_id_train(:)); string(D.subject_id_val(:)); ...
       string(D.subject_id_test(:))];
ids = regexprep(lower(strtrim(ids)), '_run_?\d+.*$', '');
ids = regexprep(ids, '[^a-z0-9]', '');

fprintf('Final cohort: %d unique subjects\n', numel(unique(ids)));

% Final cohort: 201 unique subjects

%%
capOpts = struct('maxPerRun', 40, 'dryRun', true);
S = Step13s_Select_Clinical_NoSpike_Training_C(negOpts.outFile, capOpts);
disp(S.Summary)

%     OriginalTrain    AvailableMR3Negatives    OverlapExcluded    CapExcluded    SelectedMR3Negatives    TrainSpikes    TrainNoSpikes
%     _____________    _____________________    _______________    ___________    ____________________    ___________    _____________
% 
%         20590                92685                 22652            57072              12961               16261           17290    
% 
%     OriginalTrain    AvailableMR3Negatives    OverlapExcluded    CapExcluded    SelectedMR3Negatives    TrainSpikes    TrainNoSpikes
%     _____________    _____________________    _______________    ___________    ____________________    ___________    _____________
% 
%         20590                92685                 22652            57072              12961               16261           17290    
% 
% >> 

capOpts.dryRun = false;
S = Step13s_Select_Clinical_NoSpike_Training_C(negOpts.outFile, capOpts);
disp(S.DatasetFile)
