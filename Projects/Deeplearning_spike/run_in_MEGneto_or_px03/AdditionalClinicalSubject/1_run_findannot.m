addpath('/MEG_data/LAB_MEMBERS/Vahab/Github/MCW-MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/run_in_MEGneto_or_px03/func')
root = '/MEG_data/AHW_SpikeAnalysis/Processed/ClinicalMarkedSpikes';
baseline = fullfile(root, 'BDIP_20261103_152842', ...
    'dataset_ManojPlusClinical_bp1_70_notch59_61_20261103_155918.mat');
auditFile = fullfile(root, 'recent_clinical_marked_spikes_audit_20261125_155819.csv');

C = Step13v_Find_Additional_Clinical_Subjects_C(baseline, auditFile, ...
    struct('archiveRoot', '/MEG_data/epilepsy'));

%%
dates = C.AuditRuns.StudyDate;
dates = dates(~isnat(dates));
assert(~isempty(dates), 'No exam dates could be inferred from the audit FIF paths.');

earlier = C.ArchiveStudies(C.ArchiveStudies.StudyDate < min(dates), :);
[~, first] = unique(earlier.SubjectKey, 'stable');
firstBatch = earlier(first(1:min(40, numel(first))), :);

%%
earlier = C.ArchiveStudies(C.ArchiveStudies.StudyDate < datetime(2026,1,1), :);
[~, first] = unique(earlier.SubjectKey, 'stable');
firstBatch = earlier(first(1:min(40, numel(first))), :);

outFile = fullfile(fileparts(auditFile), ...
    ['recent_clinical_marked_spikes_audit_' datestr(now,'yyyymmdd_HHMMSS') '.csv']);
B = Step0h_Audit_Clinical_Study_Batch_C(firstBatch, outFile);

%%
remaining = C.ArchiveStudies(C.ArchiveStudies.StudyDate < datetime(2026,1,1) & ...
    ~ismember(C.ArchiveStudies.SubjectKey, firstBatch.SubjectKey), :);
[~, first] = unique(remaining.SubjectKey, 'stable');
nextBatch = remaining(first(1:min(80, numel(first))), :);

outFile = fullfile(fileparts(auditFile), ...
    ['recent_clinical_marked_spikes_audit_' datestr(now,'yyyymmdd_HHMMSS') '.csv']);
Bnext = Step0h_Audit_Clinical_Study_Batch_C(nextBatch, outFile);

%%
allAudits = [string(auditFile); string(B.OutFile); string(Bnext.OutFile)];
Ccombined = Step13v_Find_Additional_Clinical_Subjects_C(baseline, allAudits);

%%
% One row per new subject
disp(Ccombined.CandidateSubjects)

% One row per eligible FIF, with exam date and processing variant
disp(Ccombined.CandidateRuns(:, ...
    {'SubjectId','StudyDate','RawFile','ProcessingVariant','AuditFile','AuditRow'}))

d = Ccombined.CandidateRuns.StudyDate;
[min(d(~isnat(d))), max(d(~isnat(d)))]