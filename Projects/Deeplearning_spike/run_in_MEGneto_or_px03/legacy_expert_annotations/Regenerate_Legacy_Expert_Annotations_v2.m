%% Regenerate legacy expert MEG spike annotations (validated v2)
%
% Rebuilds Anot files from the original Brainstorm database while keeping
% each dipole file explicitly linked to its subject and run.
%
% IMPORTANT:
%   1. This script writes to a NEW output directory.
%   2. It never deletes or overwrites legacy annotation files by default.
%   3. A file is saved only when subject, run, raw FIF, and event histories
%      pass the consistency checks below.
%
% Beta/testing version: review annotation_regeneration_audit.csv and
% manually inspect several saved annotations before copying them to the
% research server or using them for model training.

clear;
clc;
close all;

%% User settings
projectCodeDir = '/MEG_data/LAB_MEMBERS/Vahab/Github/MCW-MEGlab/FT';
toolsDir = '/MEG_data/LAB_MEMBERS/Vahab/Github/tools';
epilepsyRoot = '/MEG_data/epilepsy';
registryFile = ['/MEG_data/Research_studies/MEG_in_Epilepsy_Surgery/' ...
    'PRO00015813_Consented Patient Registry_8-17-2020.xls'];
registrySheet = 'Sheet1';

% Keep this separate from the corrupted legacy output.
saveDir = ['/MEG_data/Research_studies/Epil_annotated_data/' ...
    'annotated_info_regenerated_v2'];

addpath('/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022')
ft_defaults

addpath('/MEG_data/LAB_MEMBERS/Vahab/Github/MCW-MEGlab/MCW_MEGlab_git/FT_fucntions/External/Miscellaneous')

overwriteExisting = false;
requireRawFileExists = true;
minimumIntervalSec = 0.20;

%% Initialize paths
% restoredefaultpath;
% cd(projectCodeDir);
% addpath(genpath(projectCodeDir));
% 
% cfgInit = [];
% cfgInit.path_tools = toolsDir;
% [allpath, atlas] = vy_init(cfgInit); 

if ~exist(saveDir, 'dir')
    mkdir(saveDir);
end

%% Read consented subject identifiers
[~, ~, registryRaw] = xlsread(registryFile, registrySheet);
consentedSubjects = {};

for iRow = 2:size(registryRaw, 1)
    if size(registryRaw, 2) < 4
        error('Registry must contain subject identifiers in columns 3 and 4.');
    end

    firstPart = registryRaw{iRow, 3};
    secondPart = registryRaw{iRow, 4};
    if isTextScalar(firstPart) && isTextScalar(secondPart)
        consentedSubjects{end + 1, 1} = ... 
            [strtrim(char(firstPart)), '_', strtrim(char(secondPart))];
    end
end

consentedSubjects = unique(consentedSubjects, 'stable');
fprintf('Consented subjects loaded: %d\n', numel(consentedSubjects));

%% Find candidate Brainstorm dipole files
dipolePattern = fullfile(epilepsyRoot, '*', 'brainstorm_db', '**', ...
    'spont*', 'dipoles*.mat');
dipoleFiles = rdir(dipolePattern);

fprintf('Candidate dipole files: %d\n', numel(dipoleFiles));

% Keep the source dipole index together with its parsed identity. This
% avoids the indexing error caused by mixing compact index k with index i.
records = struct('subject', {}, 'run', {}, 'key', {}, ...
    'dipoleFile', {}, 'eventDir', {});

for iFile = 1:numel(dipoleFiles)
    dipoleFile = normalizePath(dipoleFiles(iFile).name);
    [eventDir, ~, ~] = fileparts(dipoleFile);

    [subjectName, runName, parseMessage] = ...
        parseSubjectAndRun(eventDir, epilepsyRoot);

    if ~isempty(parseMessage)
        fprintf(2, 'Skipping unparseable path: %s\n  %s\n', ...
            dipoleFile, parseMessage);
        continue
    end

    if ~any(strcmpi(consentedSubjects, subjectName))
        continue
    end

    rec.subject = subjectName;
    rec.run = runName;
    rec.key = [subjectName, '_', runName];
    rec.dipoleFile = dipoleFile;
    rec.eventDir = eventDir;
    records(end + 1) = rec; 
end

if isempty(records)
    error('No consented subject/run records were found.');
end

recordKeys = {records.key};
[uniqueKeys, firstRecordIndex] = unique(recordKeys, 'stable');
fprintf('Consented unique subject/runs: %d\n', numel(uniqueKeys));

%% Reconstruct and validate annotations
auditRows = cell(0, 8);

for iKey = 1:numel(uniqueKeys)
    expectedKey = uniqueKeys{iKey};
    rec = records(firstRecordIndex(iKey));
    outputFile = fullfile(saveDir, [expectedKey, '.mat']);

    fprintf('\n[%d/%d] %s\n', iKey, numel(uniqueKeys), expectedKey);

    if exist(outputFile, 'file') && ~overwriteExisting
        auditRows(end + 1, :) = {expectedKey, 'existing', 0, 0, '', ...
            outputFile, rec.dipoleFile, 'Not overwritten'}; 
        fprintf('  Existing output retained.\n');
        continue
    end

    % There may be more than one dipole result for the same subject/run.
    % Search event files in every associated event directory.
    matchingRecords = records(strcmp(recordKeys, expectedKey));
    eventFiles = {};
    sourceDipoles = {};

    for iRec = 1:numel(matchingRecords)
        eventMatches = rdir(fullfile(matchingRecords(iRec).eventDir, ...
            'data_Event*_trial*.mat'));
        eventFiles = [eventFiles; {eventMatches.name}']; %#ok<AGROW>
        sourceDipoles{end + 1, 1} = matchingRecords(iRec).dipoleFile; 
    end

    eventFiles = unique(eventFiles, 'stable');
    sourceDipoles = unique(sourceDipoles, 'stable');

    if isempty(eventFiles)
        auditRows(end + 1, :) = {expectedKey, 'no_event_files', 0, 0, ...
            '', outputFile, rec.dipoleFile, ...
            'No data_Event*_trial*.mat files found'}; 
        fprintf(2, '  No event files found.\n');
        continue
    end

    acceptedIntervals = zeros(0, 2);
    acceptedEventNames = {};
    rawFiles = {};
    rejectionMessages = {};

    for iEvent = 1:numel(eventFiles)
        eventFile = eventFiles{iEvent};
        S = load(eventFile);

        if ~isfield(S, 'History') || size(S.History, 1) < 3
            rejectionMessages{end + 1, 1} = ... 
                sprintf('%s: missing/short History', eventFile);
            continue
        end

        history = S.History;
        interval = parseNumericInterval(history{3, 3});
        if numel(interval) < 2 || any(~isfinite(interval(1:2)))
            rejectionMessages{end + 1, 1} = ... 
                sprintf('%s: invalid History{3,3}', eventFile);
            continue
        end
        interval = double(interval(1:2));

        if interval(2) <= interval(1) || ...
                (interval(2) - interval(1)) < minimumIntervalSec
            rejectionMessages{end + 1, 1} = ... 
                sprintf('%s: interval shorter than %.3f s', ...
                eventFile, minimumIntervalSec);
            continue
        end

        if contains(lower(eventFile), '_band')
            continue
        end

        lastHistoryText = history{end, 3};
        if ~isTextScalar(lastHistoryText) || ...
                ~contains(lower(char(lastHistoryText)), 'baseline')
            rejectionMessages{end + 1, 1} = ... 
                sprintf('%s: final History entry is not baseline', eventFile);
            continue
        end

        rawFile = extractFifPath(history{1, 3});
        if isempty(rawFile)
            rejectionMessages{end + 1, 1} = ... 
                sprintf('%s: could not parse raw FIF from History', eventFile);
            continue
        end

        [identityOK, identityMessage] = validateRawIdentity( ...
            rawFile, rec.subject, rec.run);
        if ~identityOK
            rejectionMessages{end + 1, 1} = ... 
                sprintf('%s: %s', eventFile, identityMessage);
            continue
        end

        if requireRawFileExists && ~exist(rawFile, 'file')
            rejectionMessages{end + 1, 1} = ... 
                sprintf('%s: raw FIF does not exist: %s', eventFile, rawFile);
            continue
        end

        baselineMs = parseBaselineMs(lastHistoryText);
        if isempty(baselineMs)
            baselineMs = -300;
        end

        hdr = ft_read_header(rawFile);
        fs = double(hdr.orig.sfreq);
        firstSample = double(hdr.orig.raw.first_samp);

        correctedInterval = interval - firstSample / fs - baselineMs / 1000;

        acceptedIntervals(end + 1, :) = correctedInterval; 
        [~, eventName, eventExt] = fileparts(eventFile);
        acceptedEventNames{end + 1, 1} = [eventName, eventExt]; 
        rawFiles{end + 1, 1} = normalizePath(rawFile); 
    end

    rawFiles = unique(rawFiles, 'stable');
    if isempty(acceptedIntervals)
        detail = joinMessages(rejectionMessages);
        auditRows(end + 1, :) = {expectedKey, 'no_valid_events', ...
            numel(eventFiles), 0, '', outputFile, rec.dipoleFile, detail}; 
        fprintf(2, '  No valid events. %s\n', detail);
        continue
    end

    if numel(rawFiles) ~= 1
        detail = sprintf('Accepted events point to %d different FIF files', ...
            numel(rawFiles));
        auditRows(end + 1, :) = {expectedKey, 'multiple_raw_files', ...
            numel(eventFiles), size(acceptedIntervals, 1), ...
            joinMessages(rawFiles), outputFile, rec.dipoleFile, detail}; 
        fprintf(2, '  %s; nothing saved.\n', detail);
        continue
    end

    rawFile = rawFiles{1};
    [identityOK, identityMessage] = validateRawIdentity( ...
        rawFile, rec.subject, rec.run);
    if ~identityOK
        auditRows(end + 1, :) = {expectedKey, 'identity_mismatch', ...
            numel(eventFiles), size(acceptedIntervals, 1), rawFile, ...
            outputFile, rec.dipoleFile, identityMessage}; 
        fprintf(2, '  Identity mismatch; nothing saved: %s\n', identityMessage);
        continue
    end

    % Remove exact duplicate intervals without reordering expert events.
    [acceptedIntervals, keepIndex] = unique(acceptedIntervals, 'rows', 'stable');
    acceptedEventNames = acceptedEventNames(keepIndex);

    Anot = struct();
    Anot.D_name = acceptedEventNames;
    Anot.sname = expectedKey;
    Anot.subject = rec.subject;
    Anot.run = rec.run;
    Anot.filename = rawFile;
    Anot.T_tint = acceptedIntervals;
    Anot.source_dipoles = sourceDipoles;
    Anot.generator = mfilename;
    Anot.generated_on = datestr(now, 30);
    Anot.version = 'v2-beta';

    % Final assertion immediately before saving.
    assert(strcmp(Anot.sname, [Anot.subject, '_', Anot.run]));
    [identityOK, identityMessage] = validateRawIdentity( ...
        Anot.filename, Anot.subject, Anot.run);
    assert(identityOK, '%s', identityMessage);

    save(outputFile, 'Anot', '-v7');

    detail = joinMessages(rejectionMessages);
    auditRows(end + 1, :) = {expectedKey, 'saved', numel(eventFiles), ...
        size(Anot.T_tint, 1), rawFile, outputFile, rec.dipoleFile, detail}; 
    fprintf('  Saved %d validated events: %s\n', ...
        size(Anot.T_tint, 1), outputFile);
end

%% Save audit
audit = cell2table(auditRows, 'VariableNames', { ...
    'subjectRun', 'status', 'nCandidateEvents', 'nSavedEvents', ...
    'rawFile', 'outputFile', 'dipoleFile', 'detail'});

auditCsv = fullfile(saveDir, 'annotation_regeneration_audit.csv');
auditMat = fullfile(saveDir, 'annotation_regeneration_audit.mat');
writetable(audit, auditCsv);
save(auditMat, 'audit', 'records', 'uniqueKeys', '-v7');

fprintf('\nFinished.\n');
fprintf('Output directory: %s\n', saveDir);
fprintf('Audit CSV:        %s\n', auditCsv);
fprintf('Audit MAT:        %s\n', auditMat);
disp(groupsummary(audit, 'status'));

%% Local functions
function tf = isTextScalar(value)
tf = ischar(value) || (isstring(value) && isscalar(value));
end

function pathOut = normalizePath(pathIn)
pathOut = strrep(char(pathIn), '\', '/');
end

function [subjectName, runName, message] = ...
        parseSubjectAndRun(eventDir, epilepsyRoot)
subjectName = '';
runName = '';
message = '';

eventDir = normalizePath(eventDir);
root = regexprep(normalizePath(epilepsyRoot), '/+$', '');
prefix = [lower(root), '/'];
lowerDir = lower(eventDir);

if ~startsWith(lowerDir, prefix)
    message = 'Path is outside epilepsyRoot';
    return
end

relativePath = eventDir(numel(prefix) + 1:end);
parts = strsplit(relativePath, '/');
brainstormIndex = find(strcmpi(parts, 'brainstorm_db'), 1, 'first');

if isempty(brainstormIndex) || brainstormIndex < 2
    message = 'Could not locate subject before brainstorm_db';
    return
end

subjectName = parts{1};

% Locate a RunNN token anywhere below brainstorm_db. This is more robust
% than assuming a fixed directory depth or taking the first underscore token.
runToken = regexp(eventDir, '(?i)(Run\d+)', 'tokens');
if isempty(runToken)
    message = 'Could not locate a RunNN token';
    subjectName = '';
    return
end

runName = runToken{end}{1};
runName = ['Run', regexprep(runName, '(?i)^run', '')];
end

function values = parseNumericInterval(value)
values = [];
if isnumeric(value)
    values = value;
elseif isTextScalar(value)
    values = sscanf(char(value), '%f')';
    if numel(values) < 2
        tokens = regexp(char(value), ...
            '[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?', 'match');
        values = str2double(tokens);
    end
end
end

function rawFile = extractFifPath(historyValue)
rawFile = '';
if ~isTextScalar(historyValue)
    return
end

historyText = char(historyValue);
matches = regexp(historyText, ...
    '([A-Za-z]:)?[/\\][^''"<>\r\n]*?\.fif', 'match');
if isempty(matches)
    return
end

rawFile = normalizePath(strtrim(matches{end}));
end

function baselineMs = parseBaselineMs(historyValue)
baselineMs = [];
if ~isTextScalar(historyValue)
    return
end

textValue = char(historyValue);

% Prefer the first number within brackets following "baseline".
token = regexp(textValue, ...
    '(?i)baseline[^\[]*\[\s*([-+]?\d*\.?\d+)', 'tokens', 'once');
if isempty(token)
    token = regexp(textValue, ...
        '(?i)baseline[^-+\d]*([-+]?\d*\.?\d+)', 'tokens', 'once');
end

if ~isempty(token)
    baselineMs = str2double(token{1});
    if ~isfinite(baselineMs)
        baselineMs = [];
    end
end
end

function [ok, message] = validateRawIdentity(rawFile, subjectName, runName)
normalizedRaw = lower(normalizePath(rawFile));
subjectToken = ['/', lower(subjectName), '/'];
runExpression = ['(?i)(^|[/_])', regexptranslate('escape', runName), ...
    '([/_]|$)'];

subjectOK = contains(normalizedRaw, subjectToken);
runOK = ~isempty(regexp(normalizedRaw, runExpression, 'once'));
ok = subjectOK && runOK;

if ~subjectOK
    message = sprintf('Expected subject %s, but FIF is %s', ...
        subjectName, rawFile);
elseif ~runOK
    message = sprintf('Expected run %s, but FIF is %s', runName, rawFile);
else
    message = '';
end
end

function output = joinMessages(messages)
if isempty(messages)
    output = '';
    return
end

maxMessages = min(numel(messages), 10);
output = strjoin(messages(1:maxMessages), ' | ');
if numel(messages) > maxMessages
    output = sprintf('%s | ... plus %d more', ...
        output, numel(messages) - maxMessages);
end
end
