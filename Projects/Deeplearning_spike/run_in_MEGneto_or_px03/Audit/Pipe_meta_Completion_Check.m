clear

%% -------------------- REVIEWER COMPLETION CHECK --------------------------
root   = '/MEG_data/AHW_SpikeAnalysis/Processed/Spike-NoSpike_Mat_files';
raters = {'Adi','Josh','Manoj','Pradeep'};

spath = '/MEG_data/LAB_MEMBERS/Vahab/Github/MCW-MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/MEGneto/metaprocessed';
if ~exist(spath, 'dir')
    mkdir(spath);
end

% Optional gold-standard assignment file.
% Supported formats:
%   1) Rater, Base
%      where Base is the run basename without "_<Rater>_meta_data.txt".
%   2) FileName/FullPath, Physician1, Physician2
%      as used by the AHW review assignment sheet.
assignmentFile = '/MEG_data/AHW_SpikeAnalysis/Review_sheet/review_assignments - Adi.csv';

% If assignmentFile is blank, the script tries to infer expected runs from
% per-rater files in root/<Rater>. This only works if assignment/input files
% exist independently of the meta_files folder.
minNonzeroEventRows = 1;

%% Build expected assignment table
[Expected, expectedSource] = build_expected_assignments(root, raters, assignmentFile);

if isempty(Expected)
    warning(['No independent assignment list was found. The script can still summarize existing meta files, ' ...
        'but it cannot prove which assigned runs are missing.']);
else
    fprintf('Expected assignments loaded from: %s\n', expectedSource);
    fprintf('Expected reviewer-run assignments: %d\n', height(Expected));
end

%% Build observed meta status table
Observed = table();
for rr = 1:numel(raters)
    rater = raters{rr};
    raterDir = fullfile(root, rater);
    metaDir = fullfile(raterDir, 'meta_files');
    metaFiles = dir(fullfile(metaDir, sprintf('*_%s_meta_data.txt', rater)));

    for mm = 1:numel(metaFiles)
        metaFile = fullfile(metaFiles(mm).folder, metaFiles(mm).name);
        base = erase(metaFiles(mm).name, sprintf('_%s_meta_data.txt', rater));
        row = summarize_one_meta_file(metaFile, root, rater, base, minNonzeroEventRows);
        Observed = [Observed; row]; %#ok<AGROW>
    end
end

%% Combine expected and observed
if isempty(Expected)
    Completion = Observed;
    if ~isempty(Completion)
        Completion.expected = true(height(Completion),1);
        Completion.expectedSource = repmat(string("observed_meta_only"), height(Completion), 1);
    end
else
    Completion = Expected;
    Completion.metaFile = repmat({''}, height(Completion), 1);
    Completion.metaExists = false(height(Completion), 1);
    Completion.nRows = zeros(height(Completion), 1);
    Completion.nNonzeroEventRows = zeros(height(Completion), 1);
    Completion.nValidEpochRows = zeros(height(Completion), 1);
    Completion.nInvalidEpochRows = zeros(height(Completion), 1);
    Completion.nSample0 = zeros(height(Completion), 1);
    Completion.hasSpikeMat = false(height(Completion), 1);
    Completion.hasNoSpikeMat = false(height(Completion), 1);
    Completion.status = repmat(string("missing_meta"), height(Completion), 1);
    Completion.detail = repmat(string("expected assignment but no matching meta file"), height(Completion), 1);

    for ii = 1:height(Completion)
        hit = find(strcmp(Observed.Rater, Completion.Rater{ii}) & strcmp(Observed.Base, Completion.Base{ii}), 1, 'first');
        if ~isempty(hit)
            vars = {'metaFile','metaExists','nRows','nNonzeroEventRows','nValidEpochRows','nInvalidEpochRows','nSample0', ...
                'hasSpikeMat','hasNoSpikeMat','status','detail'};
            for vv = 1:numel(vars)
                Completion.(vars{vv})(ii) = Observed.(vars{vv})(hit);
            end
        end
    end
end

if isempty(Completion)
    error('No meta files or expected assignments were found under root: %s', root);
end

%% Summary
CompletionSummary = groupsummary(Completion, {'Rater','status'});

perRater = groupsummary(Completion, 'Rater', {'sum'}, {'metaExists','nNonzeroEventRows','nValidEpochRows','nInvalidEpochRows'});
disp('=== Reviewer completion summary by status ===');
disp(CompletionSummary);

disp('=== Reviewer completion row/event totals ===');
disp(perRater);

missingOrIncomplete = Completion(Completion.status ~= "complete", :);
fprintf('Incomplete/missing reviewer-run assignments: %d\n', height(missingOrIncomplete));
if ~isempty(missingOrIncomplete)
    disp(missingOrIncomplete(:, {'Rater','Base','status','nRows','nNonzeroEventRows','nValidEpochRows','nInvalidEpochRows','detail'}));
end

writetable(Completion, fullfile(spath, 'META_ReviewerCompletion.csv'));
writetable(CompletionSummary, fullfile(spath, 'META_ReviewerCompletionSummary.csv'));
writetable(missingOrIncomplete, fullfile(spath, 'META_ReviewerMissingOrIncomplete.csv'));

fprintf('\nSaved:\n');
fprintf('  %s\n', fullfile(spath, 'META_ReviewerCompletion.csv'));
fprintf('  %s\n', fullfile(spath, 'META_ReviewerCompletionSummary.csv'));
fprintf('  %s\n', fullfile(spath, 'META_ReviewerMissingOrIncomplete.csv'));

%% ======================== LOCAL FUNCTIONS ================================
function [Expected, source] = build_expected_assignments(root, raters, assignmentFile)
    source = "";
    Expected = table();

    if ~isempty(assignmentFile) && exist(assignmentFile, 'file')
        T = readtable(assignmentFile);
        names = lower(string(T.Properties.VariableNames));
        rIdx = find(names == "rater", 1, 'first');
        bIdx = find(names == "base", 1, 'first');
        if ~isempty(rIdx) && ~isempty(bIdx)
            Expected.Rater = cellstr(string(T{:,rIdx}));
            Expected.Base = cellstr(string(T{:,bIdx}));
            Expected.expected = true(height(Expected),1);
            Expected.expectedSource = repmat(string("assignment_csv"), height(Expected), 1);
            source = assignmentFile;
            return;
        end

        fileIdx = find(names == "filename", 1, 'first');
        fullIdx = find(names == "fullpath", 1, 'first');
        p1Idx = find(names == "physician1", 1, 'first');
        p2Idx = find(names == "physician2", 1, 'first');
        if isempty(p1Idx) || isempty(p2Idx) || (isempty(fileIdx) && isempty(fullIdx))
            error(['assignmentFile must contain either Rater/Base or ' ...
                'FileName/FullPath plus Physician1/Physician2 columns.']);
        end

        rows = {};
        for ii = 1:height(T)
            fileRef = table_string_at(T, ii, fullIdx);
            if strlength(fileRef) == 0
                fileRef = table_string_at(T, ii, fileIdx);
            end
            if strlength(fileRef) == 0
                continue;
            end

            [~, base, ~] = fileparts(char(fileRef));
            for pIdx = [p1Idx p2Idx]
                raterRaw = table_string_at(T, ii, pIdx);
                rater = canonical_rater(raterRaw, raters);
                if strlength(rater) == 0
                    continue;
                end
                rows(end+1,:) = {char(rater), base, true, "review_assignment_csv"}; %#ok<AGROW>
            end
        end

        if ~isempty(rows)
            Expected = cell2table(rows, 'VariableNames', {'Rater','Base','expected','expectedSource'});
            [~, ia] = unique(strcat(Expected.Rater, "|", Expected.Base), 'stable');
            Expected = Expected(ia,:);
        end
        source = assignmentFile;
        return;
    end

    rows = {};
    for rr = 1:numel(raters)
        rater = raters{rr};
        raterDir = fullfile(root, rater);
        if ~exist(raterDir, 'dir')
            continue;
        end

        % Look for independent per-rater input/assignment files. Exclude
        % generated event outputs because those are downstream of meta files.
        ff = dir(fullfile(raterDir, '*'));
        for k = 1:numel(ff)
            if ff(k).isdir
                continue;
            end
            [~, nm, ext] = fileparts(ff(k).name);
            if ~ismember(lower(ext), {'.mat','.txt','.csv','.tsv'})
                continue;
            end
            if endsWith(nm, '_spike_events') || endsWith(nm, '_nospike_events') || ...
                    endsWith(nm, '_meta_data') || startsWith(nm, 'META_')
                continue;
            end
            rows(end+1,:) = {rater, normalize_base_name(nm, rater), true, "rater_folder_file"}; %#ok<AGROW>
        end
    end

    if ~isempty(rows)
        Expected = cell2table(rows, 'VariableNames', {'Rater','Base','expected','expectedSource'});
        [~, ia] = unique(strcat(Expected.Rater, "|", Expected.Base));
        Expected = Expected(sort(ia),:);
        source = "per-rater folder files";
    end
end

function s = table_string_at(T, rowIdx, colIdx)
    s = "";
    if isempty(colIdx)
        return;
    end
    v = T{rowIdx, colIdx};
    if iscell(v)
        if isempty(v)
            return;
        end
        v = v{1};
    end
    s = strtrim(string(v));
    if ismissing(s)
        s = "";
    end
end

function rater = canonical_rater(raw, raters)
    rater = "";
    if strlength(raw) == 0
        return;
    end
    rawKey = lower(regexprep(char(raw), '[^a-zA-Z0-9]', ''));
    for rr = 1:numel(raters)
        raterKey = lower(regexprep(raters{rr}, '[^a-zA-Z0-9]', ''));
        if strcmp(rawKey, raterKey)
            rater = string(raters{rr});
            return;
        end
    end
end

function base = normalize_base_name(name0, rater)
    base = char(name0);
    suffixes = {
        sprintf('_%s_meta_data', rater)
        '_spike_events'
        '_nospike_events'
        '_spk_DS'
        '_nospk_DS'
        '_no_spk_DS'
        '_nospike_DS'
        };
    for i = 1:numel(suffixes)
        if endsWith(base, suffixes{i})
            base = extractBefore(base, strlength(base) - strlength(suffixes{i}) + 1);
            base = char(base);
        end
    end
end

function row = summarize_one_meta_file(metaFile, root, rater, base, minNonzeroEventRows)
    row = table();
    row.Rater = {rater};
    row.Base = {base};
    row.expected = true;
    row.expectedSource = string("observed_meta");
    row.metaFile = {metaFile};
    row.metaExists = isfile(metaFile);
    row.nRows = 0;
    row.nNonzeroEventRows = 0;
    row.nValidEpochRows = 0;
    row.nInvalidEpochRows = 0;
    row.nSample0 = 0;
    row.hasSpikeMat = isfile(fullfile(root, rater, [base '_spike_events.mat']));
    row.hasNoSpikeMat = isfile(fullfile(root, rater, [base '_nospike_events.mat']));
    row.status = string("missing_meta");
    row.detail = string("");

    if ~row.metaExists
        row.detail = "meta file missing";
        return;
    end

    try
        T = read_meta_table_flexible(metaFile);
    catch ME
        row.status = string("read_failed");
        row.detail = string(ME.message);
        return;
    end

    if isempty(T)
        row.status = string("empty_meta");
        row.detail = "meta parser returned empty table";
        return;
    end

    row.nRows = height(T);
    row.nSample0 = sum(round(T.sample) == 0);
    nonzero = isfinite(T.sample) & round(T.sample) > 0;
    row.nNonzeroEventRows = sum(nonzero);
    % In these generated meta files, agree is validEpoch from event extraction.
    row.nValidEpochRows = sum(nonzero & round(T.agree) == 1);
    row.nInvalidEpochRows = sum(nonzero & round(T.agree) == 0);

    if row.nNonzeroEventRows < minNonzeroEventRows
        row.status = string("seed_only_or_no_events");
        row.detail = string(sprintf('nNonzeroEventRows=%d', row.nNonzeroEventRows));
    else
        row.status = string("complete");
        row.detail = string(sprintf('events=%d, validEpoch1=%d, validEpoch0=%d', row.nNonzeroEventRows, row.nValidEpochRows, row.nInvalidEpochRows));
    end
end

function T = read_meta_table_flexible(fn)
    try
        optsImport = detectImportOptions(fn, 'FileType', 'text');
        T0 = readtable(fn, optsImport);
    catch
        T0 = readtable(fn, 'FileType', 'text');
    end

    if isempty(T0)
        T = table();
        return;
    end

    rawNames = T0.Properties.VariableNames;
    names = lower(regexprep(rawNames, '[^a-zA-Z0-9]', ''));

    sampleIdx = find_col(names, {'sample','sampleidx','sampleindex','eventsample','eventsamplelocal','refinedsamplelocal','latency'});
    agreeIdx  = find_col(names, {'agree','accepted','accept','include','included','isspike','spike','label','decision','reviewlabel','review'});
    codeIdx   = find_col(names, {'code','eventcode','eventid','trigger','value'});

    if isempty(sampleIdx) || isempty(agreeIdx)
        if width(T0) >= 3
            sampleIdx = 1;
            agreeIdx  = 2;
            codeIdx   = 3;
        elseif width(T0) >= 2
            sampleIdx = 1;
            agreeIdx  = 2;
        else
            error('Cannot infer sample/agree columns from %s. Columns: %s', fn, strjoin(string(rawNames), ', '));
        end
    end

    sample = col_to_double(T0{:, sampleIdx});
    agree  = col_to_agree(T0{:, agreeIdx});
    if isempty(codeIdx)
        code = ones(height(T0), 1);
    else
        code = col_to_double(T0{:, codeIdx});
    end

    T = table(sample(:), agree(:), code(:), 'VariableNames', {'sample','agree','code'});
    good = ~isnan(T.sample) & ~isnan(T.agree);
    T = T(good,:);
end

function idx = find_col(names, keys)
    idx = [];
    keys = lower(regexprep(keys, '[^a-zA-Z0-9]', ''));
    for k = 1:numel(keys)
        ii = find(strcmp(names, keys{k}), 1, 'first');
        if ~isempty(ii)
            idx = ii;
            return;
        end
    end
    for k = 1:numel(keys)
        ii = find(contains(names, keys{k}), 1, 'first');
        if ~isempty(ii)
            idx = ii;
            return;
        end
    end
end

function x = col_to_double(v)
    if isnumeric(v)
        x = double(v);
    elseif iscell(v)
        x = str2double(string(v));
    elseif isstring(v) || ischar(v) || iscategorical(v)
        x = str2double(string(v));
    else
        try
            x = double(v);
        catch
            x = str2double(string(v));
        end
    end
    x = x(:);
end

function x = col_to_agree(v)
    if isnumeric(v)
        x = double(v);
        x = x(:);
        return;
    end

    s = lower(strtrim(string(v)));
    x = nan(numel(s), 1);
    yesVals = ["1","yes","y","true","t","spike","agree","accepted","accept","include","included","spk"];
    noVals  = ["0","no","n","false","f","nospike","no-spike","nonspike","reject","rejected","exclude","excluded"];

    x(ismember(s, yesVals)) = 1;
    x(ismember(s, noVals))  = 0;

    numericVals = str2double(s);
    useNum = isnan(x) & ~isnan(numericVals);
    x(useNum) = numericVals(useNum);
end
