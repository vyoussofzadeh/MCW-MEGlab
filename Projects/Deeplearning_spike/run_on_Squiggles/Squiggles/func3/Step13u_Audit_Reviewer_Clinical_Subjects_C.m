function R = Step13u_Audit_Reviewer_Clinical_Subjects_C(datasetFile)
% List the subjects represented in a saved Manoj + clinical dataset.
% Only subject IDs and training provenance are loaded.

datasetFile = string(datasetFile);
assert(isscalar(datasetFile) && isfile(datasetFile), ...
    'SubjectAudit:Dataset', 'Supply the path to a saved Manoj + clinical dataset.');

fields = {'training_source','subject_id_train','subject_id_val','subject_id_test'};
assert(all(ismember(fields,who('-file',char(datasetFile)))), ...
    'SubjectAudit:Metadata', 'The dataset is missing subject or training source metadata.');
D = load(datasetFile,fields{:});
trainIDs = string(D.subject_id_train);
valIDs = string(D.subject_id_val);
testIDs = string(D.subject_id_test);
source = string(D.training_source);
assert(numel(source) == numel(trainIDs), 'SubjectAudit:Metadata', ...
    'Training subject IDs and source tags have different row counts.');

sourceTags = ["manoj_reviewer"; "clinical_report_positive"; ...
    "clinical_mr3_reference_unmatched"; "clinical_reviewer_confirmed_no_spike"];
[knownSource, sourceIndex] = ismember(source(:),sourceTags);
assert(all(knownSource), 'SubjectAudit:Source', ...
    'Unrecognized training source tags: %s', ...
    char(strjoin(unique(source(~knownSource)),', ')));

% Step13b keeps the original Manoj validation and test splits.
trainColumns = [1; 4; 5; 6];
windowColumn = [trainColumns(sourceIndex); repmat(2,numel(valIDs),1); ...
    repmat(3,numel(testIDs),1)];
recordedIDs = [trainIDs(:); valIDs(:); testIDs(:)];
keys = lower(strtrim(recordedIDs));
keys = regexprep(keys,'_run_?\d+.*$','');
keys = regexprep(keys,'[^a-z0-9]','');
assert(all(~ismissing(keys) & strlength(keys) > 0), 'SubjectAudit:SubjectID', ...
    'At least one saved epoch has no usable subject ID.');
assert(~isempty(keys), 'SubjectAudit:Empty', 'The dataset has no saved subject IDs.');

[SubjectID,~,group] = unique(keys);
counts = accumarray([group,windowColumn],1,[numel(SubjectID),6]);
RecordedIDs = strings(size(SubjectID));
for k = 1:numel(SubjectID)
    RecordedIDs(k) = strjoin(unique(recordedIDs(group == k),'stable'),' | ');
end

reviewerColumns = {'ReviewerTrainWindows','ReviewerValWindows','ReviewerTestWindows'};
clinicalColumns = {'ClinicalSpikeWindows','ClinicalMR3NoSpikeWindows', ...
    'ClinicalReviewedNoSpikeWindows'};
subjects = [table(SubjectID,RecordedIDs), ...
    array2table(counts,'VariableNames',[reviewerColumns,clinicalColumns])];
hasReviewer = any(counts(:,1:3) > 0,2);
hasClinical = any(counts(:,4:6) > 0,2);
overlap = hasReviewer & hasClinical;
heldOutOverlap = hasClinical & any(counts(:,2:3) > 0,2);

R.DatasetFile = datasetFile;
R.Subjects = subjects;
R.ReviewerSubjects = subjects(hasReviewer,[{'SubjectID','RecordedIDs'},reviewerColumns]);
R.ClinicalSubjects = subjects(hasClinical,[{'SubjectID','RecordedIDs'},clinicalColumns]);
R.Overlap = subjects(overlap,:);
R.ClinicalHeldOutOverlap = subjects(heldOutOverlap,:);
R.Summary = table(numel(SubjectID),nnz(hasReviewer),nnz(hasClinical), ...
    nnz(counts(:,4)),nnz(counts(:,5)),nnz(counts(:,6)),nnz(overlap),nnz(heldOutOverlap), ...
    'VariableNames',{'UniqueSubjects','ReviewerSubjects','ClinicalSubjects', ...
    'ClinicalSpikeSubjects','ClinicalMR3NoSpikeSubjects','ClinicalReviewedNoSpikeSubjects', ...
    'OverlapSubjects','ClinicalHeldOutOverlapSubjects'});
end
