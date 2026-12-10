function [report, inventory] = copy_surgical_series_fif(workbook, varargin)
%COPY_SURGICAL_SERIES_FIF Preview or copy the surgical cohort's FIF files.
%   REPORT = COPY_SURGICAL_SERIES_FIF(WORKBOOK) previews the transfer.
%   REPORT = COPY_SURGICAL_SERIES_FIF(WORKBOOK, 'Copy', true) copies matches.
%
%   Reads StudyID, Lastname, Firstname and MRN from Sheet1. The default
%   'MatchBy', 'Auto' looks for complete StudyIDs and MRNs in source paths
%   and reports full-name matches for review. Use 'MatchBy', 'MRN' or
%   'MatchBy', 'StudyID' to check only that identifier. After reviewing
%   name matches, use 'MatchBy', 'Name' to select them for copying.
%   An MRN must be in a directory named for that MRN or labeled with MRN
%   in a path component. Each case may have multiple sessions and split FIFs.
%
%   [REPORT, INVENTORY] also returns counts of .fif and .fif.gz files and
%   skipped symbolic links, with masked path examples for troubleshooting.
%
%   If the source uses other naming, pass 'FolderMap', an N-by-2 string
%   array of [StudyID, source-relative folder]. Example:
%       map = ["AB123", "case_folder/session_folder"];
%       report = copy_surgical_series_fif(workbook, 'FolderMap', map);
%   A mapped case uses its explicit folders instead of token matching.
%   List the StudyID again to include additional folders for that case.
%   Pass the same FolderMap when setting 'Copy', true.
%
%   'SingleSpontSSS', true selects one spontaneous SSS or tSSS recording
%   per case. It prefers a recording already in the destination, then the
%   lowest run number and shortest filename.
%   'AllSpontSSS', true selects all spontaneous SSS and tSSS recordings,
%   including separately named processing variants. Both modes keep split
%   FIF parts together and default to
%   /data/MEG/Clinical/SurgicalSeriesWithECoG_data.
%
%   'RunsFromSheet', true selects only spontaneous SSS/tSSS recordings
%   whose run numbers are listed for their StudyID. It uses a dedicated
%   run column if present, otherwise the manually marked awake/sleep notes.
%   It defaults to /data/MEG/Clinical/Background_analysis and keeps each
%   case's source-relative folders and split FIF parts together.
%
%   'Awake9999Only', true uses the manually marked AwakeClean (9999)
%   column in Sheet1. It selects Event9999 recordings for listed cases
%   and runs under <subject>/sss/. The defaults for this mode are
%   /MEG_data/epilepsy and /MEG_data/Research_studies/MEG_backgroundstudy/data.
%
%   'AwakeAnnotationPairs', true uses the same awake worksheet column and
%   px03 defaults. It selects a listed recording with its same-directory
%   -annot.fif or .annot companion. It preserves both <subject>/sss and
%   <subject>/<session>/sss layouts, including run folders and split parts.
%
%   'SourceRoot' and 'DestinationRoot' override the defaults.
%   The report gives one row per matched file, plus unresolved cases or
%   folders. Copy mode leaves ambiguous files and conflicts for review.
%   Requires MATLAB R2019a or newer with the JVM enabled. Copy mode also
%   requires hard-link support on the destination filesystem.

    parser = inputParser;
    parser.FunctionName = mfilename;
    addRequired(parser, 'workbook', @isTextScalar);
    addParameter(parser, 'Copy', false, @(v) islogical(v) && isscalar(v));
    addParameter(parser, 'MatchBy', 'Auto', @isTextScalar);
    addParameter(parser, 'SingleSpontSSS', false, @(v) islogical(v) && isscalar(v));
    addParameter(parser, 'AllSpontSSS', false, @(v) islogical(v) && isscalar(v));
    addParameter(parser, 'RunsFromSheet', false, @(v) islogical(v) && isscalar(v));
    addParameter(parser, 'Awake9999Only', false, @(v) islogical(v) && isscalar(v));
    addParameter(parser, 'AwakeAnnotationPairs', false, @(v) islogical(v) && isscalar(v));
    addParameter(parser, 'SourceRoot', '/data/MEG/Clinical/Epil_clinical', @isTextScalar);
    addParameter(parser, 'DestinationRoot', '/data/MEG/Clinical/SurgicalSeriesWithECoG', @isTextScalar);
    addParameter(parser, 'FolderMap', strings(0, 2), @(v) isstring(v) && size(v, 2) == 2 && ismatrix(v));
    parse(parser, workbook, varargin{:});
    options = parser.Results;
    useAwakeSheet = options.Awake9999Only || options.AwakeAnnotationPairs;
    useSheetRuns = options.RunsFromSheet || useAwakeSheet;
    if options.SingleSpontSSS && (options.AllSpontSSS || useSheetRuns)
        error('SingleSpontSSS cannot be combined with a worksheet or all-runs selection.');
    end
    filterRecordings = options.SingleSpontSSS || options.AllSpontSSS || useSheetRuns;
    if useAwakeSheet && any(strcmp('SourceRoot', parser.UsingDefaults))
        options.SourceRoot = '/MEG_data/epilepsy';
    end
    if any(strcmp('DestinationRoot', parser.UsingDefaults))
        if useAwakeSheet
            options.DestinationRoot = '/MEG_data/Research_studies/MEG_backgroundstudy/data';
        elseif useSheetRuns
            options.DestinationRoot = '/data/MEG/Clinical/Background_analysis';
        elseif filterRecordings
            options.DestinationRoot = '/data/MEG/Clinical/SurgicalSeriesWithECoG_data';
        end
    end
    matchBy = validatestring(options.MatchBy, {'Auto', 'StudyID', 'MRN', 'Name'});

    if ~usejava('jvm')
        error('A MATLAB session with the JVM enabled is required.');
    end
    if ~isfile(workbook)
        error('Workbook not found. Provide a path readable on this server.');
    end

    sourceRoot = string(canonicalPath(options.SourceRoot));
    destinationRoot = string(canonicalPath(options.DestinationRoot));
    sourcePrefix = folderPrefix(sourceRoot);
    destinationPrefix = folderPrefix(destinationRoot);
    fprintf('Source folder %s\nDestination folder %s\n', sourceRoot, destinationRoot);
    if ~isfolder(sourceRoot)
        error('Source folder is unavailable: %s', sourceRoot);
    end
    if startsWith(sourcePrefix, destinationPrefix, 'IgnoreCase', ispc) || ...
            startsWith(destinationPrefix, sourcePrefix, 'IgnoreCase', ispc)
        error('Source and destination must be separate directory trees.');
    end

    cases = readCases(workbook, matchBy);
    studyIDs = string({cases.StudyID}).';
    requestedRuns = {};
    if useSheetRuns
        requestedRuns = readSheetRuns(workbook, studyIDs, useAwakeSheet);
    end
    map = validateFolderMap(options.FolderMap, studyIDs);
    if useAwakeSheet
        [sourcePaths, linkCount, linkExamples] = listSubjectSssFiles(sourceRoot, options.AwakeAnnotationPairs);
    else
        [sourcePaths, linkCount, linkExamples] = listFifFiles(sourceRoot);
    end
    relativePaths = replace(extractAfter(sourcePaths, strlength(sourcePrefix)), filesep, "/");
    pathList = cellstr(relativePaths);
    noFollow = linkOptions();

    annotationFiles = false(size(relativePaths));
    if options.AwakeAnnotationPairs
        annotationFiles = isAnnotationPath(pathList);
    end
    fifPaths = relativePaths(~annotationFiles);
    inventory = struct('FifCount', numel(fifPaths), ...
        'CompressedFifCount', nnz(endsWith(fifPaths, ".fif.gz", 'IgnoreCase', true)), ...
        'SkippedSymbolicLinks', linkCount, ...
        'MaskedFifExamples', maskedExamples(fifPaths), ...
        'MaskedSymlinkExamples', maskedExamples( ...
            replace(extractAfter(linkExamples, strlength(sourcePrefix)), filesep, "/")));
    fprintf('%d FIF files found (%d compressed) | %d symbolic links skipped\n', ...
        inventory.FifCount, inventory.CompressedFifCount, inventory.SkippedSymbolicLinks);
    if options.AwakeAnnotationPairs
        inventory.AnnotationCount = nnz(annotationFiles);
        fprintf('%d annotation files found\n', inventory.AnnotationCount);
    end

    % Each file records the strongest match for each case. Different cases
    % claiming the same file are flagged, even when the match methods differ.
    methodNames = ["Name", "MRN", "StudyID", "FolderMap"];
    methods = zeros(numel(relativePaths), numel(studyIDs), 'uint8');
    unresolved = strings(0, 7);
    for caseIndex = 1:numel(studyIDs)
        studyID = studyIDs(caseIndex);
        mappedFolders = map(strcmpi(map(:, 1), studyID), 2);
        if isempty(mappedFolders)
            matches = caseMatches(pathList, cases(caseIndex), matchBy);
            if any(matches)
                methods(:, caseIndex) = matches;
            elseif ~useSheetRuns
                if inventory.FifCount == 0
                    detail = "No regular .fif or .fif.gz files were found. Check the source inventory.";
                else
                    detail = "No matching FIF path for this case. Check the naming or supply a FolderMap.";
                end
                unresolved(end + 1, :) = [studyID, "", "", "", "missing", detail, ""];
            end
        else
            for folderIndex = 1:numel(mappedFolders)
                relativeFolder = mappedFolders(folderIndex);
                inFolder = startsWith(relativePaths, relativeFolder + "/");
                methods(inFolder, caseIndex) = 4;
                if ~any(inFolder) && ~useSheetRuns
                    unresolved(end + 1, :) = [studyID, relativeFolder, "", "", ...
                        "missing", "No FIF files found in the mapped folder.", "FolderMap"];
                end
            end
        end
    end

    selected = find(any(methods, 2));
    blockedParts = false(numel(relativePaths), 1);
    pairBlocks = strings(numel(relativePaths), 1);
    if filterRecordings
        [selected, blockedParts, selectionIssues, methods, selectedGroups] = selectSpontFiles( ...
            relativePaths, methods, studyIDs, destinationPrefix, options.SingleSpontSSS, ...
            requestedRuns, useAwakeSheet, options.AwakeAnnotationPairs, annotationFiles);
        unresolved = [unresolved; selectionIssues];
        if options.AwakeAnnotationPairs && options.Copy
            pairBlocks = pairedDestinationIssues(sourcePaths, relativePaths, ...
                destinationPrefix, selectedGroups, methods, blockedParts, matchBy, noFollow);
        end
    end
    rows = strings(numel(selected), 7);
    for row = 1:numel(selected)
        fileIndex = selected(row);
        matchedCases = methods(fileIndex, :) > 0;
        owners = studyIDs(matchedCases);
        matchMethods = methodNames(methods(fileIndex, matchedCases));
        source = sourcePaths(fileIndex);
        destination = destinationPrefix + replace(relativePaths(fileIndex), "/", filesep);

        if numel(owners) > 1 || blockedParts(fileIndex)
            status = 'ambiguous';
            detail = 'The file or another part of its recording matches more than one case.';
        elseif strcmp(matchBy, 'Auto') && matchMethods == "Name"
            status = 'review_name';
            detail = 'Verify the folder, then use MatchBy Name or supply a FolderMap.';
        elseif strlength(pairBlocks(fileIndex)) > 0
            status = 'conflict';
            detail = pairBlocks(fileIndex);
        else
            try
                [status, detail] = handleFile(char(source), char(destination), options.Copy, noFollow);
            catch problem
                status = 'error';
                detail = problem.message;
            end
        end
        rows(row, :) = [join(owners, ", "), relativePaths(fileIndex), source, ...
            destination, string(status), string(detail), join(matchMethods, ", ")];
    end

    report = array2table([rows; unresolved], 'VariableNames', ...
        {'StudyID', 'RelativePath', 'Source', 'Destination', 'Status', 'Detail', 'MatchedBy'});
    fprintf('%d StudyIDs | %d ready | %d copied | %d already present | %d need review\n', ...
        numel(studyIDs), nnz(report.Status == "ready"), nnz(report.Status == "copied"), ...
        nnz(report.Status == "already_present"), ...
        nnz(ismember(report.Status, ["missing", "ambiguous", "review_name", "conflict", "error"])));
    if useSheetRuns
        fprintf('%d StudyIDs with no explicit run selection in the sheet.\n', ...
            nnz(report.Status == "not_requested"));
    end
end

function [chosen, blocked, issues, methods, selectedGroups] = selectSpontFiles( ...
        paths, methods, studyIDs, destinationPrefix, single, requestedRuns, awakeOnly, pairMode, annotationFiles)
    issues = strings(0, 7);
    selectedGroups = {};
    useSheet = ~isempty(requestedRuns);
    annotationRows = find(annotationFiles);
    annotationPaths = cellstr(paths(annotationRows));
    for caseIndex = 1:numel(studyIDs)
        files = find(methods(:, caseIndex) & ~annotationFiles);
        runs = NaN;
        if useSheet
            runs = requestedRuns{caseIndex};
            if isempty(runs)
                issues(end + 1, :) = [studyIDs(caseIndex), "", "", "", ...
                    "not_requested", "No explicit run number found in the worksheet selection.", ""];
                continue
            end
            fileNames = regexprep(cellstr(paths(files)), '^.*/', '');
            fileRuns = cellfun(@filenameRun, fileNames);
        elseif isempty(files)
            continue
        end

        for run = reshape(runs, 1, [])
            runFiles = files;
            label = "";
            if useSheet
                runFiles = files(fileRuns == run);
                label = string(sprintf('Sheet run %d. ', run));
            end
            if isempty(runFiles)
                if isempty(files)
                    reason = "No recording FIF files matched this case's source folder or identifiers.";
                else
                    reason = "The case has recording FIF files, but none match this run number.";
                end
                issues(end + 1, :) = [studyIDs(caseIndex), "", "", "", ...
                    "missing", label + reason, ""];
                continue
            end
            present = false(numel(runFiles), 1);
            if single
                destinations = destinationPrefix + replace(paths(runFiles), "/", filesep);
                present = isfile(destinations);
            end
            [groups, incomplete, status, detail] = chooseSpontRecordings( ...
                cellstr(paths(runFiles)), present, single, awakeOnly, pairMode);
            if ~isempty(status)
                issues(end + 1, :) = [studyIDs(caseIndex), "", "", "", ...
                    string(status), label + string(detail), ""];
            end
            for i = 1:numel(incomplete)
                representative = runFiles(incomplete{i}(1));
                issues(end + 1, :) = [studyIDs(caseIndex), paths(representative), "", "", ...
                    "conflict", label + "Recording is missing a numbered FIF part or has duplicate part numbers.", ""];
            end

            groups = cellfun(@(indices) runFiles(indices), groups, 'UniformOutput', false);
            if pairMode && ~isempty(groups)
                [groups, missingPair, ambiguousPairs] = pairRunFiles( ...
                    groups, paths, annotationRows, annotationPaths);
                if missingPair > 0
                    issues(end + 1, :) = [studyIDs(caseIndex), paths(missingPair), "", "", ...
                        "missing", label + "No exact annotation companion found for this run.", ""];
                end
                for representative = reshape(ambiguousPairs, 1, [])
                    issues(end + 1, :) = [studyIDs(caseIndex), paths(representative), "", "", ...
                        "ambiguous", label + "More than one annotation filename matches this recording.", ""];
                end
            end
            if useSheet && numel(groups) > 1
                representative = cellfun(@(indices) indices(1), groups);
                groupPaths = paths(representative);
                sessionFolders = cellfun(@(path) sourceSessionFolder(path, run, pairMode), ...
                    cellstr(groupPaths), 'UniformOutput', false);
                if numel(unique(sessionFolders)) > 1
                    for example = reshape(groupPaths, 1, [])
                        issues(end + 1, :) = [studyIDs(caseIndex), example, "", "", ...
                            "ambiguous", label + "The run appears in more than one source session folder.", ""];
                    end
                    continue
                end
            end
            for i = 1:numel(groups)
                group = groups{i};
                if pairMode
                    fifRows = group(~annotationFiles(group));
                    methods(group, caseIndex) = max(methods(fifRows, caseIndex));
                end
                selectedGroups{end + 1, 1} = group;
            end
        end
    end

    blocked = false(numel(paths), 1);
    multipleOwners = sum(methods > 0, 2) > 1;
    for i = 1:numel(selectedGroups)
        group = selectedGroups{i};
        if any(multipleOwners(group))
            blocked(group) = true;
        end
    end
    chosen = unique(vertcat(zeros(0, 1), selectedGroups{:}));
end

function [paired, missing, ambiguous] = pairRunFiles(groups, paths, annotationRows, annotationPaths)
    paired = {};
    missing = 0;
    ambiguous = [];
    for i = 1:numel(groups)
        group = groups{i};
        [companions, multiple] = findAnnotationCompanions(cellstr(paths(group)), annotationPaths);
        if multiple
            ambiguous(end + 1, 1) = group(1);
        elseif isempty(companions)
            missing = group(1);
        else
            paired{end + 1, 1} = [group; annotationRows(companions)];
        end
    end
    if ~isempty(paired) || ~isempty(ambiguous)
        missing = 0;
    end
end

function [companions, multiple] = findAnnotationCompanions(recordingPaths, annotationPaths)
    names = regexprep(recordingPaths, '^.*/', '');
    recordingKeys = recordingParts(recordingPaths, names);
    recordingKeys = regexprep(recordingKeys, '^bids:', '');
    paths = unique([recordingPaths(:); recordingKeys(:)]);
    companions = [];
    multiple = false;
    for i = 1:numel(paths)
        path = paths{i};
        stem = regexprep(path, '\.fif(?:\.gz)?$', '', 'ignorecase');
        alternatives = {[stem, '-annot.fif'], [stem, '-annot.fif.gz'], ...
            [stem, '.annot'], [path, '.annot']};
        matches = find(ismember(annotationPaths, alternatives));
        if numel(matches) > 1
            multiple = true;
            return
        end
        companions = [companions; matches(:)];
    end
    companions = unique(companions);
end

function isAnnotation = isAnnotationPath(paths)
    isAnnotation = searchPaths(paths, '(?:\.annot|-annot\.fif(?:\.gz)?)$');
end
function folder = sourceSessionFolder(path, run, pairMode)
    if pairMode
        sssFolder = regexp(path, '^.*?/sss(?=/)', 'match', 'once');
        if ~isempty(sssFolder)
            folder = sssFolder;
            return
        end
    end
    folder = regexprep(path, '(?:^|/)[^/]+$', '');
    leaf = regexprep(folder, '^.*/', '');
    if filenameRun(leaf) == run
        folder = regexprep(folder, '(?:^|/)[^/]+$', '');
    end
end

function run = filenameRun(name)
    captures = regexpi(name, '(?<![A-Za-z0-9])run[ _.-]*(\d+)(?![A-Za-z0-9])', 'tokens');
    numbers = unique(cellfun(@(t) str2double(t{1}), captures));
    run = NaN;
    if isscalar(numbers)
        run = numbers;
    end
end

function [selected, incomplete, status, detail] = chooseSpontRecordings(paths, present, single, awakeOnly, pairMode)
    selected = {};
    incomplete = {};
    status = '';
    detail = '';
    names = regexprep(paths, '^.*/', '');
    if pairMode
        sleep = searchPaths(names, '(?<![A-Za-z0-9])events?[ _.-]*8888(?![A-Za-z0-9])');
        matching = ~sleep;
        missingDetail = 'No awake recording FIF candidate found for this run.';
    elseif awakeOnly
        awake = searchPaths(names, '(?<![A-Za-z0-9])events?[ _.-]*9999(?![A-Za-z0-9])');
        sleep = searchPaths(names, '(?<![A-Za-z0-9])events?[ _.-]*8888(?![A-Za-z0-9])');
        matching = awake & ~sleep;
        missingDetail = 'No Event9999 recording matched this run in the subject''s sss folder.';
    else
        spont = searchPaths(names, '(?<![A-Za-z0-9])spont(?:aneous)?(?![A-Za-z0-9])');
        sss = searchPaths(names, '(?<![A-Za-z0-9])t?sss(?![A-Za-z0-9])');
        matching = spont & sss;
        missingDetail = 'No spontaneous SSS or tSSS recording matched the filename rules.';
    end
    sidecar = searchPaths(names, ...
        '[_-](?:ave|cov|eve|events|epo|fwd|inv|proj|trans|headshape)\.fif(?:\.gz)?$');
    eligible = find(matching & ~sidecar & ~isAnnotationPath(names));
    if isempty(eligible)
        status = 'missing';
        detail = missingDetail;
        return
    end

    [keys, partNumber, isBids] = recordingParts(paths(eligible), names(eligible));
    [recordings, ~, group] = unique(keys);
    groupsToCheck = 1:numel(recordings);
    if single
        groupsPresent = unique(group(present(eligible)));
        if numel(groupsPresent) > 1
            status = 'conflict';
            detail = 'Multiple source recordings already have files in the destination for this case.';
            return
        elseif ~isempty(groupsPresent)
            groupsToCheck = groupsPresent;
        end
    end

    groups = cell(numel(recordings), 1);
    rank = Inf(numel(recordings), 3);
    for i = reshape(groupsToCheck, 1, [])
        members = group == i;
        numbers = sort(partNumber(members));
        firstPart = double(any(isBids(members)));
        expected = (firstPart:(firstPart + numel(numbers) - 1)).';
        if ~isequal(numbers, expected)
            incomplete{end + 1, 1} = eligible(members);
            continue
        end
        groups{i} = eligible(members);
        if single
            name = regexprep(recordings{i}, '^(?:bids:)?(?:.*/)?', '');
            run = filenameRun(name);
            if ~isnan(run)
                rank(i, 1) = run;
            end
            rank(i, 2:3) = [numel(name), i];
        end
    end

    complete = ~cellfun('isempty', groups);
    if single
        if any(complete)
            [~, order] = sortrows(rank);
            selected = groups(order(1));
            incomplete = {}; % Only the selected recording matters in single mode.
        end
    else
        selected = groups(complete);
    end
end

function [keys, partNumber, isBids] = recordingParts(paths, names)
    keys = paths;
    partNumber = zeros(numel(paths), 1);
    isBids = false(numel(paths), 1);
    for i = 1:numel(paths)
        name = names{i};
        [first, last, ~, ~, token] = regexpi(name, ...
            '_split-(\d+)(?=_|\.fif(?:\.gz)?$)', 'once');
        if ~isempty(first)
            isBids(i) = true;
        else
            [first, last, ~, ~, token] = regexpi(name, ...
                '-([1-9]\d*)(?=(?:_raw)?\.fif(?:\.gz)?$)', 'once');
        end
        if isempty(first)
            continue
        end
        offset = numel(paths{i}) - numel(name);
        keys{i} = [paths{i}(1:offset + first - 1), paths{i}(offset + last + 1:end)];
        if isBids(i)
            % Keep numbered BIDS recordings separate from unsplit versions.
            keys{i} = ['bids:', keys{i}];
        end
        partNumber(i) = str2double(token{1});
    end
end

function yes = isTextScalar(value)
    yes = (ischar(value) && isrow(value) && ~isempty(value)) || ...
        (isstring(value) && isscalar(value) && ~ismissing(value) && strlength(value) > 0);
end

function requests = readSheetRuns(workbook, studyIDs, awakeOnly)
    headers = readcell(workbook, 'Sheet', 'Sheet1', 'Range', '1:1', 'UseExcel', false);
    headings = cellfun(@textCell, headers, 'UniformOutput', false);
    if awakeOnly
        columns = find(searchPaths(headings, ...
            '^manually\s+marked\s+awake\s*clean\s+epochs\s*\(\s*9999\s*\)$'));
        if isempty(columns)
            error('Sheet1 is missing the Manually marked AwakeClean epochs (9999) column.');
        end
        useExplicit = false;
    else
        explicitColumns = searchPaths(headings, '(?<![A-Za-z0-9])runs?(?![A-Za-z0-9])');
        useExplicit = any(explicitColumns);
        columns = find(explicitColumns);
        if ~useExplicit
            notes = searchPaths(headings, 'manually\s+marked.*(?:awake|sleep)');
            columns = find(notes);
        end
        if isempty(columns)
            error('No dedicated Run column or manually marked awake/sleep columns found in Sheet1.');
        end
    end

    ids = readcell(workbook, 'Sheet', 'Sheet1', 'Range', 'A:A', 'UseExcel', false);
    requests = cell(numel(studyIDs), 1);
    for column = reshape(columns, 1, [])
        letter = excelColumnName(column);
        address = sprintf('%s1:%s%d', letter, letter, numel(ids));
        entries = readcell(workbook, 'Sheet', 'Sheet1', 'Range', address, 'UseExcel', false);
        for row = 2:min(numel(ids), numel(entries))
            caseIndex = find(strcmpi(studyIDs, textCell(ids{row})), 1);
            if ~isempty(caseIndex)
                runs = parseSheetRuns(entries{row}, useExplicit);
                requests{caseIndex} = unique([requests{caseIndex}, runs], 'stable');
            end
        end
    end
end

function list = parseSheetRuns(value, allowBare)
    list = [];
    if isnumeric(value) && isscalar(value)
        if allowBare && isfinite(value) && value >= 0 && value <= flintmax && value == fix(value)
            list = double(value);
        end
        return
    end
    note = textCell(value);
    if isempty(note)
        return
    end
    note = regexprep(note, '[–—−]', '-');
    while ~isempty(regexp(note, '\([^()]*\)', 'once'))
        note = regexprep(note, '\([^()]*\)', ' ');
    end
    parts = '\d+(?:\s*(?:[,;/&+-]|and|to|through)\s*\d+)*';
    label = '(?<![A-Za-z0-9])runs?[ _.-]*(?:numbers?[ _.-]*)?(?:[:#=]\s*)?';
    captures = regexpi(note, [label, '(', parts, ')'], 'tokens');
    if allowBare
        bare = strtrim(regexprep(note, label, '', 'ignorecase'));
        bare = regexprep(bare, '(?<=\d)\s+(?=\d)', ',');
        structured = regexpi(bare, ['^(', parts, ')$'], 'tokens');
        if ~isempty(structured)
            captures = structured;
        end
    end
    for i = 1:numel(captures)
        segments = regexpi(captures{i}{1}, '\s*(?:[,;/&+]|and)\s*', 'split');
        for j = 1:numel(segments)
            values = str2double(regexp(segments{j}, '\d+', 'match'));
            if numel(values) == 2 && ...
                    ~isempty(regexpi(segments{j}, '^\d+\s*(?:-|to|through)\s*\d+$', 'once'))
                if values(2) < values(1) || values(2) - values(1) > 1000
                    continue
                end
                values = values(1):values(2);
            end
            list = [list, values];
        end
    end
    list = unique(list, 'stable');
end

function name = excelColumnName(index)
    name = '';
    while index > 0
        index = index - 1;
        name = [char('A' + mod(index, 26)), name];
        index = floor(index / 26);
    end
end

function cases = readCases(workbook, matchBy)
    cells = readcell(workbook, 'Sheet', 'Sheet1', 'Range', 'A:D', 'UseExcel', false);
    if isempty(cells) || ~strcmpi(textCell(cells{1}), 'StudyID')
        error('Expected the StudyID header in Sheet1 cell A1.');
    end

    hasNames = size(cells, 2) >= 3 && strcmpi(textCell(cells{1, 2}), 'Lastname') && ...
        strcmpi(textCell(cells{1, 3}), 'Firstname');
    hasMrn = size(cells, 2) >= 4 && strcmpi(textCell(cells{1, 4}), 'MRN');
    if strcmp(matchBy, 'MRN') && ~hasMrn
        error('MRN matching requires the MRN header in Sheet1 cell D1.');
    end
    if strcmp(matchBy, 'Name') && ~hasNames
        error('Name matching requires Lastname and Firstname in Sheet1 cells B1 and C1.');
    end

    blankCase = struct('StudyID', '', 'LastName', '', 'FirstName', '', 'MRN', '');
    cases = repmat(blankCase, size(cells, 1) - 1, 1);
    for row = 2:size(cells, 1)
        value = cells{row, 1};
        id = textCell(value);
        if isempty(id) && (isempty(value) || ischar(value) || ...
                (isscalar(value) && ismissing(value)))
            continue
        end
        if isempty(regexp(id, '^[A-Za-z0-9]+$', 'once'))
            error('Expected an alphanumeric text StudyID in Sheet1 row %d.', row);
        end
        cases(row - 1).StudyID = id;
        if hasNames && any(strcmp(matchBy, {'Auto', 'Name'}))
            cases(row - 1).LastName = textCell(cells{row, 2});
            cases(row - 1).FirstName = textCell(cells{row, 3});
        end
        if hasMrn && any(strcmp(matchBy, {'Auto', 'MRN'}))
            cases(row - 1).MRN = mrnCell(cells{row, 4});
        end
    end
    cases = cases(~cellfun('isempty', {cases.StudyID}));
    if isempty(cases)
        error('No StudyIDs were found in the workbook.');
    end
    [~, firstOccurrence] = unique(lower(string({cases.StudyID})), 'stable');
    cases = cases(firstOccurrence);
end

function text = textCell(value)
    text = '';
    if ischar(value) || (isstring(value) && isscalar(value) && ~ismissing(value))
        text = strtrim(char(value));
    end
end

function mrn = mrnCell(value)
    if isnumeric(value) && isscalar(value) && isfinite(value) && ...
            value > 0 && value <= flintmax && value == fix(value)
        mrn = sprintf('%.0f', value);
    else
        mrn = textCell(value);
    end
    if isempty(regexp(mrn, '^\d+$', 'once'))
        mrn = '';
    else
        mrn = regexprep(mrn, '^0+', '');
    end
end

function methods = caseMatches(paths, record, matchBy)
    methods = zeros(numel(paths), 1, 'uint8');
    if isempty(paths)
        return
    end

    left = '(?<![A-Za-z0-9])';
    right = '(?![A-Za-z0-9])';
    if any(strcmp(matchBy, {'Auto', 'Name'}))
        namePattern = fullNamePattern(record.FirstName, record.LastName);
        if ~isempty(namePattern)
            methods(searchPaths(paths, [left, namePattern, right])) = 1;
        end
    end
    if any(strcmp(matchBy, {'Auto', 'MRN'})) && ~isempty(record.MRN)
        number = ['0*', record.MRN];
        labeled = [left, 'MRN[^A-Za-z0-9/]*', number, right];
        mrnPattern = labeled;
        % Date-shaped directory names need an explicit MRN label.
        datePattern = '^(?:19|20)\d{2}(?:0[1-9]|1[012])(?:0[1-9]|[12]\d|3[01])$';
        if isempty(regexp(record.MRN, datePattern, 'once'))
            mrnPattern = [labeled, '|(?:^|/)', number, '/'];
        end
        methods(searchPaths(paths, mrnPattern)) = 2;
    end
    if any(strcmp(matchBy, {'Auto', 'StudyID'}))
        methods(searchPaths(paths, [left, record.StudyID, right])) = 3;
    end
end

function matches = searchPaths(paths, pattern)
    matches = ~cellfun('isempty', regexpi(paths, pattern, 'once'));
end

function pattern = fullNamePattern(firstName, lastName)
    pattern = '';
    gap = '[^A-Za-z0-9/]*';
    first = strjoin(regexp(firstName, '[A-Za-z0-9]+', 'match'), gap);
    if isempty(first)
        return
    end
    variants = regexp(lastName, '/', 'split');
    choices = {};
    for i = 1:numel(variants)
        last = strjoin(regexp(variants{i}, '[A-Za-z0-9]+', 'match'), gap);
        if ~isempty(last)
            choices{end + 1} = [first, gap, last];
            choices{end + 1} = [last, gap, first];
        end
    end
    if ~isempty(choices)
        pattern = ['(?:', strjoin(choices, '|'), ')'];
    end
end

function examples = maskedExamples(paths)
    shapes = regexprep(paths, '[^0-9/_. -]', 'A');
    shapes = unique(regexprep(shapes, '[0-9]', '0'), 'stable');
    count = min(5, numel(shapes));
    if count == 0
        examples = strings(0, 1);
    else
        examples = shapes(round(linspace(1, numel(shapes), count)));
    end
end

function map = validateFolderMap(map, studyIDs)
    if isempty(map)
        return
    end
    if any(ismissing(map(:)))
        error('FolderMap contains a missing value.');
    end
    map(:, 1) = strtrim(map(:, 1));
    if any(~ismember(lower(map(:, 1)), lower(studyIDs)))
        error('FolderMap contains a StudyID outside the workbook.');
    end
    for i = 1:size(map, 1)
        folder = map(i, 2);
        parts = split(folder, "/");
        if any(ismember(parts, ["", ".", ".."])) || ...
                contains(folder, string(char(92))) || contains(folder, ":")
            error('FolderMap row %d must use a source-relative folder with / separators.', i);
        end
    end
end

function [files, linkCount, linkExamples] = listSubjectSssFiles(root, includeAnnotations)
    files = strings(0, 1);
    linkCount = 0;
    linkExamples = strings(0, 1);
    subjects = immediateSubFolders(root);
    for i = 1:numel(subjects)
        subject = string(subjects{i});
        if javaMethod('isSymbolicLink', 'java.nio.file.Files', asPath(subject))
            linkCount = linkCount + 1;
            linkExamples(end + 1, 1) = subject;
            continue
        end
        [folders, skipped] = subjectSssFolders(char(subject));
        linkCount = linkCount + numel(skipped);
        linkExamples = [linkExamples; string(skipped(:))];
        for j = 1:numel(folders)
            [caseFiles, skippedCount, examples] = listFifFiles(folders{j}, includeAnnotations);
            files = [files; caseFiles];
            linkCount = linkCount + skippedCount;
            linkExamples = [linkExamples; examples];
        end
    end
    files = sort(files);
    linkExamples = linkExamples(1:min(10, numel(linkExamples)));
end

function [folders, skipped] = subjectSssFolders(subject)
    folders = {};
    skipped = {};
    parents = [{subject}; immediateSubFolders(subject)];
    noFollow = linkOptions();
    for i = 1:numel(parents)
        parent = parents{i};
        [~, name] = fileparts(parent);
        if i > 1 && strcmp(name, 'sss')
            continue
        end
        sss = fullfile(parent, 'sss');
        if javaMethod('isSymbolicLink', 'java.nio.file.Files', asPath(parent))
            skipped{end + 1, 1} = parent;
        elseif javaMethod('isSymbolicLink', 'java.nio.file.Files', asPath(sss))
            skipped{end + 1, 1} = sss;
        elseif javaMethod('isDirectory', 'java.nio.file.Files', asPath(sss), noFollow)
            folders{end + 1, 1} = sss;
        end
    end
end

function folders = immediateSubFolders(root)
    folders = cell(0, 1);
    noFollow = linkOptions();
    stream = javaMethod('newDirectoryStream', 'java.nio.file.Files', asPath(root));
    closeStream = onCleanup(@() stream.close());
    entries = stream.iterator();
    while entries.hasNext()
        entry = entries.next();
        if javaMethod('isDirectory', 'java.nio.file.Files', entry, noFollow) || ...
                javaMethod('isSymbolicLink', 'java.nio.file.Files', entry)
            folders{end + 1, 1} = char(entry.toString());
        end
    end
end
function [files, linkCount, linkExamples] = listFifFiles(root, includeAnnotations)
    extensions = [".fif", ".fif.gz"];
    if nargin > 1 && includeAnnotations
        extensions(end + 1) = ".annot";
    end
    noFollow = linkOptions();
    walkOptions = javaArray('java.nio.file.FileVisitOption', 0);
    stream = javaMethod('walk', 'java.nio.file.Files', asPath(root), walkOptions);
    closeStream = onCleanup(@() stream.close());
    entries = stream.iterator();
    files = strings(0, 1);
    linkCount = 0;
    linkExamples = strings(0, 1);
    while entries.hasNext()
        entry = entries.next();
        path = string(char(entry.toString()));
        if endsWith(path, extensions, 'IgnoreCase', true) && ...
                javaMethod('isRegularFile', 'java.nio.file.Files', entry, noFollow)
            files(end + 1, 1) = path;
        elseif javaMethod('isSymbolicLink', 'java.nio.file.Files', entry)
            linkCount = linkCount + 1;
            if numel(linkExamples) < 10
                linkExamples(end + 1, 1) = path;
            end
        end
    end
    files = sort(files);
end

function reasons = pairedDestinationIssues(sourcePaths, relativePaths, ...
        destinationPrefix, groups, methods, blocked, matchBy, noFollow)
    reasons = strings(numel(relativePaths), 1);
    for i = 1:numel(groups)
        group = groups{i};
        if any(blocked(group)) || (strcmp(matchBy, 'Auto') && any(max(methods(group, :), [], 2) == 1))
            continue
        end
        details = strings(numel(group), 1);
        for j = 1:numel(group)
            index = group(j);
            source = sourcePaths(index);
            destination = destinationPrefix + replace(relativePaths(index), "/", filesep);
            try
                [status, detail] = handleFile(char(source), char(destination), false, noFollow);
                if strcmp(status, 'conflict')
                    details(j) = string(detail);
                end
            catch problem
                details(j) = string(problem.message);
            end
        end
        conflicts = strlength(details) > 0;
        if any(conflicts)
            reasons(group) = "A file in this recording pair has a destination conflict or could not be checked.";
            reasons(group(conflicts)) = details(conflicts);
        end
    end
end

function [status, detail] = handleFile(source, destination, doCopy, noFollow)
    if ~javaMethod('isRegularFile', 'java.nio.file.Files', asPath(source), noFollow) || ...
            ~strcmp(canonicalPath(source), source)
        error('Source is no longer a regular file at the discovered path.');
    end
    if ~strcmp(canonicalPath(destination), destination)
        error('A symbolic link or path alias redirects the destination.');
    end
    if javaMethod('exists', 'java.nio.file.Files', asPath(destination), noFollow)
        [status, detail] = existingFileStatus(source, destination, noFollow);
    elseif doCopy
        [status, detail] = copyVerified(source, destination, noFollow);
    else
        status = 'ready';
        detail = '';
    end
end

function [status, detail] = existingFileStatus(source, destination, noFollow)
    if javaMethod('isRegularFile', 'java.nio.file.Files', asPath(destination), noFollow) && ...
            filesMatch(source, destination)
        status = 'already_present';
        detail = 'Destination matches the source byte for byte.';
    else
        status = 'conflict';
        detail = 'Destination exists and is not an identical regular file.';
    end
end

function [status, detail] = copyVerified(source, destination, noFollow)
    parent = fileparts(destination);
    [ok, message] = mkdir(parent);
    if ~ok
        error('Could not create the destination folder: %s', message);
    end
    if ~strcmp(canonicalPath(destination), destination)
        error('A symbolic link or path alias redirects the destination.');
    end

    attributes = javaArray('java.nio.file.attribute.FileAttribute', 0);
    stagePath = javaMethod('createTempFile', 'java.nio.file.Files', ...
        asPath(parent), '.fif-copy-', '.part', attributes);
    stage = char(stagePath.toString());
    cleanup = onCleanup(@() deleteStage(stage));
    copyOptions = javaArray('java.nio.file.CopyOption', 1);
    copyOptions(1) = javaMethod('valueOf', 'java.nio.file.StandardCopyOption', 'REPLACE_EXISTING');
    javaMethod('copy', 'java.nio.file.Files', asPath(source), stagePath, copyOptions);
    if ~filesMatch(source, stage)
        error('Copied bytes differ from the source. Check whether the source is changing.');
    end

    % A hard link publishes the verified copy atomically without replacing a
    % destination created by another run. The temporary link is then removed.
    try
        javaMethod('createLink', 'java.nio.file.Files', asPath(destination), asPath(stage));
    catch problem
        if javaMethod('exists', 'java.nio.file.Files', asPath(destination), noFollow)
            [status, detail] = existingFileStatus(source, destination, noFollow);
            return
        end
        error('Could not publish the verified copy using a hard link: %s', problem.message);
    end
    status = 'copied';
    detail = '';
end

function matches = filesMatch(first, second)
    firstPath = asPath(first);
    secondPath = asPath(second);
    firstSize = javaMethod('size', 'java.nio.file.Files', firstPath);
    secondSize = javaMethod('size', 'java.nio.file.Files', secondPath);
    matches = false;
    if firstSize ~= secondSize
        return
    end

    [a, message] = fopen(first, 'rb');
    if a < 0
        error('Could not open the source for verification. %s', message);
    end
    closeA = onCleanup(@() fclose(a));
    [b, message] = fopen(second, 'rb');
    if b < 0
        error('Could not open the copy for verification. %s', message);
    end
    closeB = onCleanup(@() fclose(b));

    blockSize = 4 * 1024 * 1024;
    remaining = uint64(firstSize);
    while remaining > 0
        count = min(blockSize, double(remaining));
        offset = uint64(firstSize) - remaining;
        firstBytes = verificationBlock(a, count, offset, 'Source');
        secondBytes = verificationBlock(b, count, offset, 'Copy');
        if ~isequal(firstBytes, secondBytes)
            return
        end
        remaining = remaining - uint64(count);
    end

    if javaMethod('size', 'java.nio.file.Files', firstPath) ~= firstSize || ...
            javaMethod('size', 'java.nio.file.Files', secondPath) ~= secondSize
        error('A file changed size during byte verification.');
    end
    matches = true;
end

function bytes = verificationBlock(fileID, count, offset, label)
    [bytes, actualCount] = fread(fileID, count, '*uint8');
    if actualCount ~= count
        error('%s verification at byte offset %d read %d of %d bytes. %s', ...
            label, offset, actualCount, count, ferror(fileID));
    end
end

function deleteStage(stage)
    try
        javaMethod('deleteIfExists', 'java.nio.file.Files', asPath(stage));
    catch problem
        warning('Could not remove temporary copy %s. %s', stage, problem.message);
    end
end

function options = linkOptions()
    options = javaArray('java.nio.file.LinkOption', 1);
    options(1) = javaMethod('valueOf', 'java.nio.file.LinkOption', 'NOFOLLOW_LINKS');
end

function prefix = folderPrefix(folder)
    prefix = folder;
    if ~endsWith(prefix, filesep)
        prefix = prefix + string(filesep);
    end
end

function path = canonicalPath(value)
    file = javaObject('java.io.File', char(value));
    path = char(file.getCanonicalPath());
end

function path = asPath(value)
    file = javaObject('java.io.File', char(value));
    path = file.toPath();
end
