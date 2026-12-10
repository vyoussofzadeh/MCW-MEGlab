folderMap = ["EF002", "kaja_john"];
pairOpts = {'AwakeAnnotationPairs', true, 'FolderMap', folderMap};

workbook = '/MEG_data/Research_studies/MEG_backgroundstudy/SurgicalSerieswithECoG_update_112726.xlsx';
isfile(workbook)

plan = copy_surgical_series_fif(workbook, pairOpts{:});
disp(plan(:, {'StudyID', 'RelativePath', 'Status', 'Detail'}))

%%
folderMap = [
    "EF002", "kaja_john"
    "EF003", "drechsler_leddy"
    "EF004", "mears_teresa"
    "EF005", "mitchell_lawrence"
    "EF006", "mendoza_isabella"
    "EF007", "lardinois_kala"
    "EF010", "shallow_lewis"
    "EF019", "graf_jordan"
];

pairOpts = {'AwakeAnnotationPairs', true, 'FolderMap', folderMap};
plan = copy_surgical_series_fif(workbook, pairOpts{:});
disp(plan(:, {'StudyID', 'RelativePath', 'Status', 'Detail'}))

%%
subID = 'kaja_john/090701'; runs = [1 6];

subID = 'drechsler_leddy/110617'; runs = [6:9];

subID = 'mears_teresa/121003'; runs = [2,3];

subID = 'mendoza_isabella/130823'; runs = [7];

subID = 'shallow_lewis/170126'; runs = [5,6];

sourceBase = '/MEG_data/epilepsy';
destinationBase = '/MEG_data/Research_studies/MEG_backgroundstudy/data';

result = copy_meg_run_pairs(subID, runs, sourceBase, destinationBase);
