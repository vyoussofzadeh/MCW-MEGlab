function auditResults = Pipe_audit_Manoj_all_assignments()
% Audit all recordings assigned to Manoj in Physician1/2/3.
%
% Run:
%   auditResults = Pipe_audit_Manoj_all_assignments;
%
% This is read-only. It compares the assignment CSV with Manoj's reviewer
% folder and reports missing raw FIF and/or SpikeScout event files.

%% Configuration
targetReviewer = "Manoj";
assignmentFile = "review_assignments - Manoj_10-11-2026.csv";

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
manojDir = fullfile(rootDir, "Reviewer", "data", "sss", targetReviewer);
rawSourceDir = fullfile(rootDir, "MEG_data", "sss");
eventSourceDirs = {fullfile(rootDir, "Reviewer", "Event_times"), ...
    fullfile(rootDir, "MEG_data", "sss", "Spike_times")};

assert(isfile(assignCsv), 'Assignment CSV not found: %s', assignCsv);
assert(isfolder(manojDir), 'Manoj reviewer folder not found: %s', manojDir);

%% Select Manoj in any physician column
T = readtable(assignCsv, 'TextType', 'string', ...
    'VariableNamingRule', 'preserve');
physicianVars = ["Physician1", "Physician2", "Physician3"];
requiredVars = ["Subject", "RunNum", "FileName", physicianVars];
missingVars = setdiff(requiredVars, string(T.Properties.VariableNames));
assert(isempty(missingVars), ...
    'Assignment CSV is missing required column(s): %s', ...
    strjoin(missingVars, ', '));

nRows = height(T);
isAssigned = false(nRows, 1);
reviewerRole = strings(nRows, 1);
for p = 1:numel(physicianVars)
    values = strtrim(string(T.(char(physicianVars(p)))));
    match = strcmpi(values, targetReviewer);
    isAssigned = isAssigned | match;
    for r = find(match).'
        if reviewerRole(r) == ""
            reviewerRole(r) = physicianVars(p);
        else
            reviewerRole(r) = reviewerRole(r) + "+" + physicianVars(p);
        end
    end
end

Jobs = T(isAssigned, {'Subject', 'RunNum', 'FileName'});
Jobs.ReviewerRole = reviewerRole(isAssigned);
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

assert(~isempty(Jobs), ...
    'No assignments for Manoj were found in Physician1/2/3.');

%% Check destination and source availability
nJobs = height(Jobs);
rawFile = strings(nJobs, 1);
eventFile = Jobs.FileName;
rawInManojFolder = false(nJobs, 1);
eventInManojFolder = false(nJobs, 1);
rawAtSource = false(nJobs, 1);
eventAtSource = false(nJobs, 1);
status = strings(nJobs, 1);
recommendedAction = strings(nJobs, 1);

for k = 1:nJobs
    rawFile(k) = regexprep(eventFile(k), ...
        '_spk_DS\.eve$', '.fif', 'ignorecase');

    rawInManojFolder(k) = isfile(fullfile(manojDir, rawFile(k)));
    eventInManojFolder(k) = isfile(fullfile(manojDir, eventFile(k)));
    rawAtSource(k) = isfile(fullfile(rawSourceDir, rawFile(k)));

    for d = 1:numel(eventSourceDirs)
        if isfile(fullfile(eventSourceDirs{d}, eventFile(k)))
            eventAtSource(k) = true;
            break;
        end
    end

    if rawInManojFolder(k) && eventInManojFolder(k)
        status(k) = "COMPLETE";
        recommendedAction(k) = "None";
    elseif ~rawInManojFolder(k) && ~eventInManojFolder(k)
        status(k) = "MISSING_BOTH";
        if rawAtSource(k) && eventAtSource(k)
            recommendedAction(k) = "Copy raw FIF and event from source";
        elseif rawAtSource(k)
            recommendedAction(k) = "Copy raw FIF; event missing at source";
        elseif eventAtSource(k)
            recommendedAction(k) = "Copy event; raw FIF missing at source";
        else
            recommendedAction(k) = "Both files also missing at source";
        end
    elseif ~rawInManojFolder(k)
        status(k) = "MISSING_RAW";
        if rawAtSource(k)
            recommendedAction(k) = "Copy raw FIF from source";
        else
            recommendedAction(k) = "Raw FIF also missing at source";
        end
    else
        status(k) = "MISSING_EVENT";
        if eventAtSource(k)
            recommendedAction(k) = "Copy event file from source";
        else
            recommendedAction(k) = "Event file also missing at source";
        end
    end
end

auditResults = table(Jobs.Subject, Jobs.RunNum, Jobs.ReviewerRole, ...
    rawFile, eventFile, rawInManojFolder, eventInManojFolder, ...
    rawAtSource, eventAtSource, status, recommendedAction, ...
    'VariableNames', {'Subject', 'RunNum', 'ReviewerRole', 'RawFile', ...
    'EventFile', 'RawInManojFolder', 'EventInManojFolder', ...
    'RawAtSource', 'EventAtSource', 'Status', 'RecommendedAction'});

missingResults = auditResults(auditResults.Status ~= "COMPLETE", :);

%% Display and save reports
fprintf('\nManoj assignment audit across Physician1/2/3\n');
fprintf('Assignment file: %s\n', assignCsv);
fprintf('Destination:     %s\n\n', manojDir);

roleSummary = groupsummary(auditResults, 'ReviewerRole');
disp(roleSummary(:, {'ReviewerRole', 'GroupCount'}));

statusSummary = groupsummary(auditResults, 'Status');
disp(statusSummary(:, {'Status', 'GroupCount'}));

if isempty(missingResults)
    fprintf('All assigned recordings have both raw FIF and event files.\n');
else
    fprintf('Missing-file details:\n');
    disp(missingResults(:, {'Subject', 'RunNum', 'ReviewerRole', ...
        'RawInManojFolder', 'EventInManojFolder', 'RawAtSource', ...
        'EventAtSource', 'Status', 'RecommendedAction'}));
end

timestamp = datestr(now, 'yyyymmdd_HHMMSS');
allCsv = fullfile(sheetDir, ...
    sprintf('audit_Manoj_all_assignments_%s.csv', timestamp));
missingCsv = fullfile(sheetDir, ...
    sprintf('audit_Manoj_missing_only_%s.csv', timestamp));
writetable(auditResults, allCsv);
writetable(missingResults, missingCsv);

fprintf('Full audit CSV:    %s\n', allCsv);
fprintf('Missing-only CSV:  %s\n', missingCsv);
end
