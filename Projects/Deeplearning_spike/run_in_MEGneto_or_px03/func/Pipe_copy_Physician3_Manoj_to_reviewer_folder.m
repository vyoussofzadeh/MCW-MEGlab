function copySummary = Pipe_copy_Physician3_Manoj_to_reviewer_folder()
% Copy Manoj's additional assignments from Physician3 only.
%
% Run:
%   copySummary = Pipe_copy_Physician3_Manoj_to_reviewer_folder;
%
% Raw MEG and events -> Reviewer/data/sss/Manoj

%% Configuration
targetReviewer = "Manoj";
assignmentColumn = "Physician3";
assignmentFile = "review_assignments - Manoj_10-11-2026.csv";
overwriteExisting = false;
dryRun = false;       % Set true to preview without copying.
expectedJobs = 60;    % Warning only.

rootDir = "/MEG_data/AHW_SpikeAnalysis";
if ~isfolder(rootDir)
    windowsRoot = "Z:\AHW_SpikeAnalysis";
    if isfolder(windowsRoot)
        rootDir = windowsRoot;
    else
        error(['AHW SpikeAnalysis root was not found. Checked:\n' ...
            '  /MEG_data/AHW_SpikeAnalysis\n' ...
            '  Z:\AHW_SpikeAnalysis']);
    end
end

sheetDir = fullfile(rootDir, "Review_sheet");
assignCsv = fullfile(sheetDir, assignmentFile);
rawDir = fullfile(rootDir, "MEG_data", "sss");
eventDirs = {fullfile(rootDir, "Reviewer", "Event_times"), ...
    fullfile(rootDir, "MEG_data", "sss", "Spike_times")};
eventDest = fullfile(rootDir, "Reviewer", "data", "sss", targetReviewer);
rawDest = eventDest;

assert(isfile(assignCsv), 'Assignment CSV not found: %s', assignCsv);
assert(isfolder(rawDir), 'Raw MEG source directory not found: %s', rawDir);

%% Select only Physician3 == Manoj
T = readtable(assignCsv, 'TextType', 'string', ...
    'VariableNamingRule', 'preserve');
requiredVars = ["Subject", "RunNum", "FileName", assignmentColumn];
missingVars = setdiff(requiredVars, string(T.Properties.VariableNames));
assert(isempty(missingVars), ...
    'Assignment CSV is missing required column(s): %s', ...
    strjoin(missingVars, ', '));

reviewers = strtrim(string(T.(char(assignmentColumn))));
Jobs = T(strcmpi(reviewers, targetReviewer), ...
    {'Subject', 'RunNum', 'FileName'});
Jobs.Subject = strtrim(string(Jobs.Subject));
Jobs.FileName = strtrim(string(Jobs.FileName));
if ~isnumeric(Jobs.RunNum)
    Jobs.RunNum = str2double(string(Jobs.RunNum));
end
Jobs = Jobs(Jobs.Subject ~= "" & ~isnan(Jobs.RunNum) & ...
    Jobs.FileName ~= "", :);
[~, uniqueIdx] = unique(Jobs(:, {'Subject', 'RunNum'}), ...
    'rows', 'stable');
Jobs = Jobs(uniqueIdx, :);

assert(~isempty(Jobs), 'No Physician3 assignments for Manoj were found.');
fprintf('Assignment file: %s\n', assignCsv);
fprintf('Selected %d unique Physician3 assignments for Manoj.\n', ...
    height(Jobs));
if height(Jobs) ~= expectedJobs
    warning('Expected %d assignments, but found %d.', ...
        expectedJobs, height(Jobs));
end

if dryRun
    fprintf('DRY RUN: no files will be copied.\n');
else
    if ~isfolder(rawDest), mkdir(rawDest); end
    if ~isfolder(eventDest), mkdir(eventDest); end
end

emptyLog = struct('FileType',"",'Reviewer',"",'Subject',"", ...
    'RunNum',NaN,'Source',"",'Destination',"",'Action',"",'Message',"");
logRows = emptyLog([]);

%% Copy raw MEG and event files
for k = 1:height(Jobs)
    subject = Jobs.Subject(k);
    runNum = Jobs.RunNum(k);

    rawFiles = find_raw_files(rawDir, subject, runNum);
    if isempty(rawFiles)
        logRows(end+1) = make_log("MEG", subject, runNum, "", rawDest, ... %#ok<AGROW>
            "MISSING", "No matching raw MEG .fif file was found.");
    else
        for f = 1:numel(rawFiles)
            sourceFile = rawFiles(f);
            destinationFile = fullfile(rawDest, file_name(sourceFile));
            [action, message] = copy_one(sourceFile, destinationFile, ...
                overwriteExisting, dryRun);
            logRows(end+1) = make_log("MEG", subject, runNum, ... %#ok<AGROW>
                sourceFile, destinationFile, action, message);
        end
    end

    eventFiles = find_event_files(eventDirs, subject, runNum, ...
        Jobs.FileName(k));
    if isempty(eventFiles)
        logRows(end+1) = make_log("EVENT", subject, runNum, "", eventDest, ... %#ok<AGROW>
            "MISSING", "No matching spike-event .eve file was found.");
    else
        for f = 1:numel(eventFiles)
            sourceFile = eventFiles(f);
            destinationFile = fullfile(eventDest, file_name(sourceFile));
            [action, message] = copy_one(sourceFile, destinationFile, ...
                overwriteExisting, dryRun);
            logRows(end+1) = make_log("EVENT", subject, runNum, ... %#ok<AGROW>
                sourceFile, destinationFile, action, message);
        end
    end
end

%% Save log and display summary
logTable = struct2table(logRows);
timestamp = datestr(now, 'yyyymmdd_HHMMSS');
logCsv = fullfile(sheetDir, ...
    sprintf('copy_Manoj_Physician3_%s.csv', timestamp));
writetable(logTable, logCsv);

fileTypes = ["MEG"; "EVENT"];
copied = zeros(2,1);
skipped = zeros(2,1);
wouldCopy = zeros(2,1);
missing = zeros(2,1);
failed = zeros(2,1);
for i = 1:numel(fileTypes)
    actions = logTable.Action(logTable.FileType == fileTypes(i));
    copied(i) = sum(actions == "COPIED");
    skipped(i) = sum(actions == "SKIP_EXISTS");
    wouldCopy(i) = sum(actions == "WOULD_COPY");
    missing(i) = sum(actions == "MISSING");
    failed(i) = sum(actions == "FAILED");
end

copySummary = table(fileTypes, copied, skipped, wouldCopy, missing, ...
    failed, 'VariableNames', {'FileType','Copied','SkippedExisting', ...
    'WouldCopy','Missing','Failed'});
disp(copySummary);
fprintf('Raw MEG destination: %s\n', rawDest);
fprintf('Event destination:   %s\n', eventDest);
fprintf('Copy log:            %s\n', logCsv);
if any(copySummary.Missing > 0 | copySummary.Failed > 0)
    warning('Some files were missing or failed. Review the copy log.');
end

    function row = make_log(fileType, subject, runNum, source, ...
            destination, action, message)
        row = struct('FileType',string(fileType), ...
            'Reviewer',targetReviewer, 'Subject',string(subject), ...
            'RunNum',double(runNum), 'Source',string(source), ...
            'Destination',string(destination), 'Action',string(action), ...
            'Message',string(message));
    end
end

function files = find_raw_files(rawDir, subject, runNum)
% Find raw FIF files for one subject/run, excluding event FIF files.
subjectEscaped = regexptranslate('escape', char(subject));
runRegex = sprintf('^%s_(?:run|Run)0?%d_.*\.fif$', ...
    subjectEscaped, runNum);
listing = dir(fullfile(rawDir, sprintf('%s_*.fif', char(subject))));
if isempty(listing)
    files = strings(0,1);
    return;
end
names = string({listing.name});
keep = ~cellfun('isempty', regexpi(cellstr(names), runRegex, 'once')) ...
    & ~endsWith(names, '-eve.fif', 'IgnoreCase', true);
listing = listing(keep);
files = strings(numel(listing),1);
for i = 1:numel(listing)
    files(i) = string(fullfile(listing(i).folder, listing(i).name));
end
files = unique(files, 'stable');
end


function files = find_event_files(eventDirs, subject, runNum, eventName)
% Prefer the exact CSV filename, then fall back to subject/run matching.
files = strings(0,1);
for d = 1:numel(eventDirs)
    eventDir = eventDirs{d};
    if ~isfolder(eventDir), continue; end
    exactFile = fullfile(eventDir, eventName);
    if isfile(exactFile)
        files = string(exactFile);
        return;
    end
end

subjectEscaped = regexptranslate('escape', char(subject));
runRegex = sprintf('^%s_(?:run|Run)0?%d_.*_spk_DS\.eve$', ...
    subjectEscaped, runNum);
for d = 1:numel(eventDirs)
    eventDir = eventDirs{d};
    if ~isfolder(eventDir), continue; end
    listing = dir(fullfile(eventDir, sprintf('%s_*', char(subject))));
    keep = ~cellfun('isempty', ...
        regexpi({listing.name}, runRegex, 'once'));
    listing = listing(keep);
    if isempty(listing), continue; end
    files = strings(numel(listing),1);
    for i = 1:numel(listing)
        files(i) = string(fullfile(listing(i).folder, listing(i).name));
    end
    files = unique(files, 'stable');
    return;
end
end


function [action, message] = copy_one(sourceFile, destinationFile, ...
        overwriteExisting, dryRun)
sourceFile = char(sourceFile);
destinationFile = char(destinationFile);

if isfile(destinationFile) && ~overwriteExisting
    action = "SKIP_EXISTS";
    message = "Destination already exists.";
    return;
end
if dryRun
    action = "WOULD_COPY";
    message = "Dry run; no file copied.";
    return;
end

if overwriteExisting
    [ok, copyMessage] = copyfile(sourceFile, destinationFile, 'f');
else
    [ok, copyMessage] = copyfile(sourceFile, destinationFile);
end
if ok
    action = "COPIED";
    message = "";
else
    action = "FAILED";
    message = string(copyMessage);
end
end


function name = file_name(pathValue)
[~, baseName, extension] = fileparts(char(pathValue));
name = string(baseName) + string(extension);
end
