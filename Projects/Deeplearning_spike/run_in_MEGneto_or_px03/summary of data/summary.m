S = load(evalOpts.datasetFile, ...
    'subject_id_train', 'subject_id_val', 'subject_id_test', 'training_source');

normalizeID = @(x) regexprep(lower(strtrim(string(x))), '[^a-z0-9]', '');
trainID = normalizeID(S.subject_id_train);
source = string(S.training_source);

manojTrain = unique(trainID(source == "manoj_reviewer"));
clinicalTrain = unique(trainID(source == "clinical_report_positive"));
valID = unique(normalizeID(S.subject_id_val));
testID = unique(normalizeID(S.subject_id_test));
manojAll = unique([manojTrain; valID; testID]);

fprintf('Manoj: %d train | %d validation | %d test | %d total\n', ...
    numel(manojTrain), numel(valID), numel(testID), numel(manojAll));
fprintf('Clinical added to training: %d subjects\n', numel(clinicalTrain));
fprintf('Combined training: %d subjects\n', numel(unique(trainID)));
fprintf('Combined across all splits: %d subjects\n', ...
    numel(unique([trainID; valID; testID])));

%%
| Source | Training | Validation | Test | Total |
|---|---:|---:|---:|---:|
| Manoj | 44 | 9 | 9 | **62** |
| Clinical added | 49 | — | — | **49** |
| Combined | **93** | **9** | **9** | **111** |
