%% Step0_Audit_Recent_Clinical_Marked_Spikes.m
% Inventory recent clinical MEG annotation files without changing source data.
% This audit does not assume that every annotation is an epileptiform spike;
% annotation descriptions must be checked before epoch extraction.

clc;
clear;

opts.clinicalRoot = '/MEG_data/epilepsy';
opts.lookbackMonths = 3;
opts.spontaneousOnly = true;
opts.outDir = ['/MEG_data/AHW_SpikeAnalysis/Processed/', ...
    'ClinicalMarkedSpikes'];

assert(isfolder(opts.clinicalRoot), ...
    'Clinical epilepsy folder not found: %s', opts.clinicalRoot);
if ~isfolder(opts.outDir)
    mkdir(opts.outDir);
end

% endDate = dateshift(datetime('today'), 'start', 'day');
% startDate = endDate - calmonths(opts.lookbackMonths);

startDate = datetime(2026, 1, 1);
endDate   = datetime(2026, 11, 3);

fprintf('Clinical annotation audit: %s through %s\n', ...
    datestr(startDate, 'yyyy-mm-dd'), datestr(endDate, 'yyyy-mm-dd'));

annFiles = dir(fullfile(opts.clinicalRoot, '**', '*-annot.fif'));
Rows = cell(0,15);

for ii = 1:numel(annFiles)
    annotFile = fullfile(annFiles(ii).folder, annFiles(ii).name);
    relFolder = erase(string(annFiles(ii).folder), ...
        string(opts.clinicalRoot) + string(filesep));
    parts = split(relFolder, filesep);
    if isempty(parts)
        continue;
    end

    subjectId = string(parts(1));
    if startsWith(lower(subjectId), 'test_vahab') || ...
            startsWith(lower(subjectId), 'test vahab')
        continue;
    end

    [studyDate, dateToken] = parse_study_date(relFolder);
    if isnat(studyDate) || studyDate < startDate || studyDate > endDate
        continue;
    end

    pathLower = lower(string(annotFile));
    isSpontaneous = contains(pathLower, 'spont');
    if opts.spontaneousOnly && ~isSpontaneous
        continue;
    end

    rawFile = erase(string(annotFile), '-annot.fif') + '.fif';
    rawFound = isfile(rawFile);

    runFolder = string(get_last_folder(annFiles(ii).folder));
    runKey = subjectId + "|" + dateToken + "|" + runFolder;

    candidateFiles = find_candidate_files( ...
        annFiles(ii).folder, annFiles(ii).name);
    candidateFound = ~isempty(candidateFiles);
    if candidateFound
        candidateFile = string(candidateFiles{1});
    else
        candidateFile = "";
    end

    processingVariant = identify_processing_variant(annFiles(ii).name);
    eligiblePositive = rawFound;
    eligibleHardNegative = rawFound && candidateFound;

    Rows(end+1,:) = {char(subjectId), studyDate, char(dateToken), ...
        char(runFolder), char(runKey), char(processingVariant), ...
        annotFile, char(rawFile), char(candidateFile), ...
        rawFound, candidateFound, isSpontaneous, ...
        eligiblePositive, eligibleHardNegative, annFiles(ii).datenum}; %#ok<SAGROW>
end

varNames = {'SubjectId','StudyDate','StudyDateToken','RunFolder','RunKey', ...
    'ProcessingVariant','AnnotationFile','RawFile','CandidateFile', ...
    'RawFound','CandidateFound','IsSpontaneous','EligiblePositive', ...
    'EligibleHardNegative','AnnotationDatenum'};
Audit = cell2table(Rows, 'VariableNames', varNames);

if isempty(Audit)
    warning('No recent clinical annotation files met the audit criteria.');
    Audit.PotentialDuplicateVariant = false(height(Audit),1);
else
    Audit.StudyDate = datetime(Audit.StudyDate);
    Audit.AnnotationModified = datetime(Audit.AnnotationDatenum, ...
        'ConvertFrom','datenum');
    Audit.AnnotationDatenum = [];

    [groupId, ~] = findgroups(string(Audit.RunKey));
    groupCount = splitapply(@numel, groupId, groupId);
    Audit.PotentialDuplicateVariant = groupCount(groupId) > 1;

    Audit = sortrows(Audit, {'StudyDate','SubjectId','RunFolder'}, ...
        {'descend','ascend','ascend'});
end

stamp = datestr(now, 'yyyymmdd_HHMMSS');
outFile = fullfile(opts.outDir, ...
    ['recent_clinical_marked_spikes_audit_' stamp '.csv']);
writetable(Audit, outFile);

fprintf('\nAudit saved:\n%s\n', outFile);
fprintf('Eligible annotated positive files: %d\n', ...
    sum(Audit.EligiblePositive));
fprintf('Files with detector candidates also available: %d\n', ...
    sum(Audit.EligibleHardNegative));
fprintf('Unique clinical subjects: %d\n', ...
    numel(unique(string(Audit.SubjectId))));
fprintf('Potential duplicate processing variants: %d\n', ...
    sum(Audit.PotentialDuplicateVariant));
fprintf(['Next: inspect annotation descriptions and retain only confirmed ', ...
    'epileptiform-spike marks before extracting training epochs.\n']);

%% Local helpers
function [studyDate, token] = parse_study_date(relFolder)
tokenCell = regexp(char(relFolder), ...
    '(?:^|[\\/])(\d{6})(?:[\\/]|$)', 'tokens', 'once');
if isempty(tokenCell)
    studyDate = NaT;
    token = "";
    return;
end
token = string(tokenCell{1});
try
    studyDate = datetime(token, 'InputFormat','yyMMdd');
catch
    studyDate = NaT;
end
end

function name = get_last_folder(folderPath)
[~, name] = fileparts(folderPath);
end

function files = find_candidate_files(runFolder, annotName)
files = {};
base = erase(annotName, '-annot.fif');
searchDirs = {runFolder, fullfile(runFolder, 'spike_detector_out')};
patterns = {[base '_spk*.eve'], '*_spk_DS.eve', '*_spk_MR*.eve'};
for dd = 1:numel(searchDirs)
    if ~isfolder(searchDirs{dd})
        continue;
    end
    for pp = 1:numel(patterns)
        D = dir(fullfile(searchDirs{dd}, patterns{pp}));
        for kk = 1:numel(D)
            files{end+1,1} = fullfile(D(kk).folder, D(kk).name); %#ok<AGROW>
        end
    end
end
files = unique(files, 'stable');
end

function variant = identify_processing_variant(fileName)
name = lower(string(fileName));
if contains(name, 'ecgclean_ic_raw')
    variant = "ecgClean_ic";
elseif contains(name, 'ecgclean_raw')
    variant = "ecgClean";
elseif contains(name, '_t_sss') || contains(name, '_sss')
    variant = "sss";
else
    variant = "other";
end
end
