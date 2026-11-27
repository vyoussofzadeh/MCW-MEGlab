%% ------------------------------------------------------------------------
% Step10_Build_Reviewer_Event_Validation_Set.m
%
% Build an event-level validation set using reviewer-final .eve files as the
% reference standard, then optionally score original/classic/SpikeScout
% detections against that reference.
%
% Outputs:
%   Validation_reference_events.csv
%   Validation_detection_events.csv
%   Validation_event_matches.csv
%   Validation_file_summary.csv
%   Validation_detector_summary.csv
%   Validation_Event_Set.mat
% -------------------------------------------------------------------------

clc; clear;

%% ======================== USER SETTINGS =================================

opts.ftRoot = '/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022';

% Raw FIF search roots. Used to read Fs/first_samp so .eve sample numbers
% become the same seconds shown by mne_browse.
opts.rawSearchDirs = {
    '/MEG_data/AHW_SpikeAnalysis/Reviewer/data/sss'
    '/MEG_data/AHW_SpikeAnalysis/MEG_data/sss'
    '/MEG_data/AHW_SpikeAnalysis/MEG_data'
    '/MEG_data/epilepsy'
    };

% Reviewer-final/reference event files. Put the reviewed/accepted .eve files
% here. Multiple folders are ok; non-existing folders are skipped.
opts.referenceEveDirs = {
    '/MEG_data/AHW_SpikeAnalysis/Reviewer/data/sss'
    };
opts.referenceEvePattern = '*_spk_DS.eve';

% Reviewer annot files are the evidence that a reviewer actually reviewed
% that recording. Reference events are restricted to reviewer/base pairs
% with a matching annot file when requireAnnotForReferenceEvents is true.
opts.reviewAnnotDirs = {
    '/MEG_data/AHW_SpikeAnalysis/Reviewer/data/sss'
    };
opts.reviewAnnotPattern = '*-annot.fif';
opts.requireAnnotForReferenceEvents = true;

% Optional comparator 1: original/classic event files from the older workflow.
opts.originalEveDirs = {
    '/MEG_data/AHW_SpikeAnalysis/MEG_data/sss/Spike_times'
    };
opts.originalDetectorName = 'OriginalClassicEVE';

% Optional comparator 2: exported SpikeScout/classic .eve files.
% Leave empty until you have exported files you want to score.
opts.detectionEveDirs = {};
opts.detectionEvePattern = '*.eve';
opts.detectionEveDetectorName = 'SpikeScoutExportEVE';

% Optional comparator 3: SpikeScout candidate MAT outputs. If enabled, the
% script reads Tfull/Treviewed and uses a time column if found.
opts.detectionMatDirs = {};
opts.detectionMatPattern = '*_refined_full.mat';
opts.detectionMatDetectorName = 'SpikeScoutMAT';
opts.detectionMatMode = 'auto-spike';  % 'all' or 'auto-spike'

% Event matching tolerance for validation.
opts.matchToleranceSec = 0.200;

% Leave [] to keep all event codes. If you only want spike marks, set for
% example [1001 1111].
opts.keepEventCodes = [];

% Output folder.
opts.outDir = '/MEG_data/AHW_SpikeAnalysis/Processed/reviewer_validation';

% Fallbacks only used if FieldTrip cannot read a header.
opts.fallbackFs = 1000;
opts.fallbackFirstSample = 0;

%% ======================== INITIALIZE =====================================

if ~exist(opts.outDir, 'dir')
    mkdir(opts.outDir);
end

if ~isempty(opts.ftRoot) && exist(opts.ftRoot, 'dir')
    addpath(opts.ftRoot);
    ft_defaults;
end

fprintf('Building reviewer-event validation set...\n');
fprintf('Match tolerance: %.0f ms\n', opts.matchToleranceSec * 1000);

%% ======================== BUILD REVIEWED-RUN TABLE =======================

Reviewed = build_reviewed_annot_table(opts.reviewAnnotDirs, opts.reviewAnnotPattern, ...
    opts.rawSearchDirs);

if isempty(Reviewed)
    warning(['No reviewer annot files were found. Update opts.reviewAnnotDirs ', ...
        'if you want reviewed-data counts based on *-annot.fif files.']);
else
    fprintf('\nReviewed annot files: %d reviewer-run file(s), %d unique run(s), %d reviewer(s).\n', ...
        height(Reviewed), numel(unique(Reviewed.Base)), numel(unique(Reviewed.Reviewer)));
end

%% ======================== BUILD REFERENCE ================================

Reference = build_eve_event_table(opts.referenceEveDirs, opts.referenceEvePattern, ...
    'ReviewerFinal', opts.rawSearchDirs, opts.keepEventCodes, opts);

if opts.requireAnnotForReferenceEvents && ~isempty(Reviewed) && ~isempty(Reference)
    nBefore = height(Reference);
    Reference = filter_reference_by_reviewed_annot(Reference, Reviewed);
    fprintf('Reference events after annot-file gate: %d / %d retained.\n', height(Reference), nBefore);
end

if isempty(Reference)
    error(['No reviewer-final .eve events were found after annot-file filtering. Update opts.referenceEveDirs ', ...
        'or opts.reviewAnnotDirs.']);
end

fprintf('\nReference events: %d across %d event file(s), %d base(s).\n', ...
    height(Reference), numel(unique(Reference.SourceFile)), numel(unique(Reference.Base)));

%% ======================== BUILD DETECTIONS ===============================

Detection = table();

Original = build_eve_event_table(opts.originalEveDirs, '*.eve', opts.originalDetectorName, ...
    opts.rawSearchDirs, opts.keepEventCodes, opts);
Detection = append_table(Detection, Original);

Exported = build_eve_event_table(opts.detectionEveDirs, opts.detectionEvePattern, ...
    opts.detectionEveDetectorName, opts.rawSearchDirs, opts.keepEventCodes, opts);
Detection = append_table(Detection, Exported);

MatDet = build_mat_detection_table(opts.detectionMatDirs, opts.detectionMatPattern, ...
    opts.detectionMatDetectorName, opts.detectionMatMode, opts.rawSearchDirs, opts);
Detection = append_table(Detection, MatDet);

if isempty(Detection)
    warning('No detection/comparator events found. Saved reference table only.');
    Matches = table();
    DetectorSummary = table();
else
    fprintf('Detection/comparator events: %d across %d detector source(s).\n', ...
        height(Detection), numel(unique(Detection.Detector)));
    [Matches, DetectorSummary] = score_all_detectors(Reference, Detection, opts.matchToleranceSec);
end

%% ======================== FILE SUMMARY ==================================

FileSummary = summarize_validation_files(Reference, Detection);

%% ======================== SAVE OUTPUTS ==================================

reviewedCsv = fullfile(opts.outDir, 'Validation_reviewed_files.csv');
refCsv = fullfile(opts.outDir, 'Validation_reference_events.csv');
detCsv = fullfile(opts.outDir, 'Validation_detection_events.csv');
matCsv = fullfile(opts.outDir, 'Validation_event_matches.csv');
fileCsv = fullfile(opts.outDir, 'Validation_file_summary.csv');
sumCsv = fullfile(opts.outDir, 'Validation_detector_summary.csv');
outMat = fullfile(opts.outDir, 'Validation_Event_Set.mat');

if ~isempty(Reviewed), writetable(Reviewed, reviewedCsv, 'FileType', 'text', 'Delimiter', ','); end
writetable(Reference, refCsv, 'FileType', 'text', 'Delimiter', ',');
if ~isempty(Detection), writetable(Detection, detCsv, 'FileType', 'text', 'Delimiter', ','); end
if ~isempty(Matches), writetable(Matches, matCsv, 'FileType', 'text', 'Delimiter', ','); end
writetable(FileSummary, fileCsv, 'FileType', 'text', 'Delimiter', ',');
if ~isempty(DetectorSummary), writetable(DetectorSummary, sumCsv, 'FileType', 'text', 'Delimiter', ','); end

save(outMat, 'Reviewed', 'Reference', 'Detection', 'Matches', 'FileSummary', 'DetectorSummary', 'opts');

fprintf('\nSaved validation outputs:\n');
if ~isempty(Reviewed), fprintf('  %s\n', reviewedCsv); end
fprintf('  %s\n', refCsv);
if ~isempty(Detection), fprintf('  %s\n', detCsv); end
if ~isempty(Matches), fprintf('  %s\n', matCsv); end
fprintf('  %s\n', fileCsv);
if ~isempty(DetectorSummary), fprintf('  %s\n', sumCsv); end
fprintf('  %s\n', outMat);

if ~isempty(DetectorSummary)
    fprintf('\n=== Detector summary ===\n');
    disp(DetectorSummary);
end

fprintf('\nStep 10 complete.\n');

%% ======================== LOCAL FUNCTIONS ================================

function T = build_eve_event_table(eveDirs, pattern, detectorName, rawSearchDirs, keepCodes, opts)
    T = table();
    files = list_files_recursive(eveDirs, pattern);

    for ii = 1:numel(files)
        fn = files{ii};
        base = infer_base_from_filename(fn);
        rawFile = find_matching_raw_file(base, rawSearchDirs, fn);
        [Fs, firstSample, nSamplesRaw, durationSec, firstSource] = read_raw_timing(rawFile, opts);

        try
            E = read_eve_numeric(fn);
        catch ME
            warning('Could not read EVE file: %s\n%s', fn, ME.message);
            continue;
        end

        if isempty(E)
            continue;
        end

        [sample, code, eveTimeSec] = parse_eve_columns(E, Fs);

        if ~isempty(keepCodes)
            keep = ismember(round(code), keepCodes);
            sample = sample(keep);
            code = code(keep);
            eveTimeSec = eveTimeSec(keep);
        end

        if isempty(sample)
            continue;
        end

        [timeSec, firstUsed, timeSource] = samples_to_seconds(sample, Fs, firstSample, nSamplesRaw, durationSec, eveTimeSec);

        n = numel(sample);
        Ti = table();
        Ti.Base = repmat(string(base), n, 1);
        Ti.Detector = repmat(string(detectorName), n, 1);
        Ti.SourceKind = repmat(string('eve'), n, 1);
        Ti.Reviewer = repmat(infer_reviewer_from_path(fn), n, 1);
        Ti.SourceFile = repmat(string(fn), n, 1);
        Ti.RawFile = repmat(string(rawFile), n, 1);
        Ti.EventIndex = (1:n)';
        Ti.EventSample = double(sample(:));
        Ti.EventCode = double(code(:));
        Ti.EventTimeSec = double(timeSec(:));
        Ti.Fs = repmat(double(Fs), n, 1);
        Ti.FirstSampleHeader = repmat(double(firstSample), n, 1);
        Ti.FirstSampleUsed = repmat(double(firstUsed), n, 1);
        Ti.FirstSampleSource = repmat(string(firstSource), n, 1);
        Ti.TimeSource = repmat(string(timeSource), n, 1);
        Ti.Score = nan(n,1);
        Ti.Label = repmat(string(''), n, 1);

        T = append_table(T, Ti);
    end
end

function T = build_mat_detection_table(matDirs, pattern, detectorName, mode, rawSearchDirs, opts)
    T = table();
    files = list_files_recursive(matDirs, pattern);

    for ii = 1:numel(files)
        fn = files{ii};
        try
            S = load(fn);
        catch ME
            warning('Could not load MAT file: %s\n%s', fn, ME.message);
            continue;
        end

        if isfield(S, 'Treviewed')
            Tab = S.Treviewed;
        elseif isfield(S, 'Tfull')
            Tab = S.Tfull;
        else
            continue;
        end

        if isempty(Tab) || ~istable(Tab)
            continue;
        end

        t = get_best_time_from_table(Tab);
        if isempty(t)
            warning('No usable time column found in MAT table: %s', fn);
            continue;
        end

        keep = true(height(Tab), 1);
        label = repmat(string(''), height(Tab), 1);
        autoLabel = get_optional_string_column(Tab, {'autoFeedbackLabel','autoFB','pseudoLabel','autoLabel'});
        reviewLabel = get_optional_string_column(Tab, {'reviewLabel','review','humanLabel'});

        if ~isempty(autoLabel)
            label = autoLabel;
        elseif ~isempty(reviewLabel)
            label = reviewLabel;
        end

        switch lower(mode)
            case 'all'
                keep = true(height(Tab), 1);
            case 'auto-spike'
                if ~isempty(autoLabel)
                    keep = lower(strtrim(autoLabel)) == "auto-spike" | lower(strtrim(autoLabel)) == "spike";
                elseif ~isempty(reviewLabel)
                    keep = lower(strtrim(reviewLabel)) == "spike";
                else
                    warning('No auto/review label column in %s; using all rows.', fn);
                    keep = true(height(Tab), 1);
                end
            otherwise
                error('Unknown detectionMatMode: %s', mode);
        end

        t = t(keep);
        label = label(keep);
        if isempty(t)
            continue;
        end

        base = infer_base_from_filename(fn);
        if isfield(S, 'rawFile') && ~isempty(S.rawFile)
            rawFile = char(string(S.rawFile));
        else
            rawFile = find_matching_raw_file(base, rawSearchDirs, fn);
        end
        [Fs, firstSample, ~, ~, firstSource] = read_raw_timing(rawFile, opts);

        score = get_optional_numeric_column(Tab, {'probSpike','prob','p','modelProb'});
        if isempty(score)
            score = nan(height(Tab),1);
        end
        score = score(keep);

        n = numel(t);
        Ti = table();
        Ti.Base = repmat(string(base), n, 1);
        Ti.Detector = repmat(string(detectorName), n, 1);
        Ti.SourceKind = repmat(string('mat'), n, 1);
        Ti.Reviewer = repmat(string(''), n, 1);
        Ti.SourceFile = repmat(string(fn), n, 1);
        Ti.RawFile = repmat(string(rawFile), n, 1);
        Ti.EventIndex = find(keep);
        Ti.EventSample = nan(n,1);
        Ti.EventCode = nan(n,1);
        Ti.EventTimeSec = double(t(:));
        Ti.Fs = repmat(double(Fs), n, 1);
        Ti.FirstSampleHeader = repmat(double(firstSample), n, 1);
        Ti.FirstSampleUsed = repmat(double(firstSample), n, 1);
        Ti.FirstSampleSource = repmat(string(firstSource), n, 1);
        Ti.Score = double(score(:));
        Ti.Label = label(:);

        T = append_table(T, Ti);
    end
end

function [Matches, Summary] = score_all_detectors(Reference, Detection, tolSec)
    detectors = unique(Detection.Detector, 'stable');
    Matches = table();
    rows = {};

    for dd = 1:numel(detectors)
        detName = detectors(dd);
        Dd = Detection(Detection.Detector == detName, :);
        bases = union(unique(Reference.Base), unique(Dd.Base), 'stable');

        TP = 0; FP = 0; FN = 0; refN = 0; detN = 0; totalDur = 0;

        for bb = 1:numel(bases)
            base = bases(bb);
            Rb = Reference(Reference.Base == base, :);
            Db = Dd(Dd.Base == base, :);

            [Mb, stats] = match_one_base(Rb, Db, detName, tolSec);
            Matches = append_table(Matches, Mb);

            TP = TP + stats.TP;
            FP = FP + stats.FP;
            FN = FN + stats.FN;
            refN = refN + height(Rb);
            detN = detN + height(Db);
            if ~isempty(Rb)
                dur = max(Rb.EventTimeSec) - min(Rb.EventTimeSec);
                if isfinite(dur) && dur > 0
                    totalDur = totalDur + dur;
                end
            end
        end

        sens = safe_div(TP, TP + FN);
        ppv = safe_div(TP, TP + FP);
        f1 = safe_div(2 * sens * ppv, sens + ppv);
        fpPerMin = safe_div(FP, totalDur / 60);

        rows(end+1,:) = {char(detName), refN, detN, TP, FP, FN, sens, ppv, f1, fpPerMin, tolSec}; %#ok<AGROW>
    end

    Summary = cell2table(rows, 'VariableNames', ...
        {'Detector','NReference','NDetected','TP','FP','FN','Sensitivity','Precision','F1','FP_per_min','ToleranceSec'});
end

function [M, stats] = match_one_base(R, D, detName, tolSec)
    M = table();
    stats = struct('TP',0,'FP',0,'FN',0);

    nR = height(R);
    nD = height(D);
    if nR == 0 && nD == 0
        return;
    end

    pairRows = {};
    for i = 1:nR
        dt = abs(D.EventTimeSec - R.EventTimeSec(i));
        hits = find(dt <= tolSec);
        for h = 1:numel(hits)
            j = hits(h);
            pairRows(end+1,:) = {i, j, dt(j)}; %#ok<AGROW>
        end
    end

    matchedR = false(nR,1);
    matchedD = false(nD,1);

    if ~isempty(pairRows)
        P = cell2table(pairRows, 'VariableNames', {'RefIdx','DetIdx','AbsDt'});
        P = sortrows(P, 'AbsDt');
        for p = 1:height(P)
            ri = P.RefIdx(p);
            di = P.DetIdx(p);
            if ~matchedR(ri) && ~matchedD(di)
                matchedR(ri) = true;
                matchedD(di) = true;
                M = append_table(M, make_match_row(R(ri,:), D(di,:), detName, 'TP', D.EventTimeSec(di) - R.EventTimeSec(ri)));
            end
        end
    end

    for di = find(~matchedD)'
        M = append_table(M, make_match_row(table(), D(di,:), detName, 'FP', NaN));
    end
    for ri = find(~matchedR)'
        M = append_table(M, make_match_row(R(ri,:), table(), detName, 'FN', NaN));
    end

    stats.TP = sum(matchedR);
    stats.FP = sum(~matchedD);
    stats.FN = sum(~matchedR);
end

function row = make_match_row(R, D, detName, outcome, dtSec)
    if ~isempty(R)
        base = R.Base;
        refTime = R.EventTimeSec;
        refFile = R.SourceFile;
        refCode = R.EventCode;
    else
        base = D.Base;
        refTime = NaN;
        refFile = string('');
        refCode = NaN;
    end

    if ~isempty(D)
        detTime = D.EventTimeSec;
        detFile = D.SourceFile;
        detCode = D.EventCode;
        detScore = D.Score;
        detLabel = D.Label;
    else
        detTime = NaN;
        detFile = string('');
        detCode = NaN;
        detScore = NaN;
        detLabel = string('');
    end

    row = table();
    row.Base = string(base);
    row.Detector = string(detName);
    row.Outcome = string(outcome);
    row.RefTimeSec = double(refTime);
    row.DetTimeSec = double(detTime);
    row.DeltaSec = double(dtSec);
    row.RefCode = double(refCode);
    row.DetCode = double(detCode);
    row.DetScore = double(detScore);
    row.DetLabel = string(detLabel);
    row.RefFile = string(refFile);
    row.DetFile = string(detFile);
end

function Reviewed = build_reviewed_annot_table(annotDirs, pattern, rawSearchDirs)
    Reviewed = table();
    files = list_files_recursive(annotDirs, pattern);
    rows = {};

    for ii = 1:numel(files)
        annotFile = files{ii};
        base = infer_base_from_filename(annotFile);
        reviewer = infer_reviewer_from_path(annotFile);
        rawFile = find_matching_raw_file(base, rawSearchDirs, annotFile);
        hasRaw = ~isempty(rawFile) && exist(rawFile, 'file');
        rows(end+1,:) = {char(base), char(reviewer), annotFile, rawFile, hasRaw}; %#ok<AGROW>
    end

    if isempty(rows)
        return;
    end

    Reviewed = cell2table(rows, 'VariableNames', {'Base','Reviewer','AnnotFile','RawFile','HasRaw'});
    key = strcat(string(Reviewed.Reviewer), "|", string(Reviewed.Base), "|", string(Reviewed.AnnotFile));
    [~, ia] = unique(key, 'stable');
    Reviewed = Reviewed(ia,:);
end

function Reference = filter_reference_by_reviewed_annot(Reference, Reviewed)
    if isempty(Reference) || isempty(Reviewed)
        return;
    end

    refKey = strcat(string(Reference.Reviewer), "|", string(Reference.Base));
    reviewedKey = strcat(string(Reviewed.Reviewer), "|", string(Reviewed.Base));
    keep = ismember(refKey, reviewedKey);

    if ~any(keep)
        warning(['No reviewer/base matches between reference events and annot files. ', ...
            'Falling back to base-only annot filter.']);
        keep = ismember(string(Reference.Base), string(Reviewed.Base));
    end

    Reference = Reference(keep, :);
end
function FileSummary = summarize_validation_files(Reference, Detection)
    bases = unique(Reference.Base, 'stable');
    rows = {};
    for ii = 1:numel(bases)
        base = bases(ii);
        Rb = Reference(Reference.Base == base, :);
        nRef = height(Rb);
        rawFile = '';
        if ~isempty(Rb)
            rawFile = char(Rb.RawFile(1));
        end
        if isempty(Detection)
            nDet = 0;
            detNames = "";
        else
            Db = Detection(Detection.Base == base, :);
            nDet = height(Db);
            detNames = strjoin(unique(Db.Detector, 'stable'), ',');
        end
        rows(end+1,:) = {char(base), rawFile, nRef, nDet, char(detNames)}; %#ok<AGROW>
    end
    FileSummary = cell2table(rows, 'VariableNames', {'Base','RawFile','NReferenceEvents','NDetectionEvents','DetectorsPresent'});
end

function files = list_files_recursive(dirs0, pattern)
    files = {};
    if isempty(dirs0)
        return;
    end
    if ischar(dirs0) || isstring(dirs0)
        dirs0 = cellstr(dirs0);
    end
    for d = 1:numel(dirs0)
        root = dirs0{d};
        if ~exist(root, 'dir')
            continue;
        end
        L = dir(fullfile(root, '**', pattern));
        for i = 1:numel(L)
            if ~L(i).isdir
                files{end+1,1} = fullfile(L(i).folder, L(i).name); %#ok<AGROW>
            end
        end
    end
    files = unique(files, 'stable');
end

function E = read_eve_numeric(fn)
    txt = fileread(fn);
    lines = regexp(txt, '\r\n|\n|\r', 'split');
    rows = {};
    maxCols = 0;
    for i = 1:numel(lines)
        s = strtrim(lines{i});
        if isempty(s) || startsWith(s, '#')
            continue;
        end
        nums = sscanf(s, '%f')';
        if numel(nums) < 1
            continue;
        end
        rows{end+1,1} = nums; %#ok<AGROW>
        maxCols = max(maxCols, numel(nums));
    end
    if isempty(rows)
        E = [];
        return;
    end
    E = nan(numel(rows), maxCols);
    for i = 1:numel(rows)
        E(i,1:numel(rows{i})) = rows{i};
    end
    E = E(~isnan(E(:,1)), :);
end

function [sample, code, eveTimeSec] = parse_eve_columns(E, Fs)
    sample = double(E(:,1));
    eveTimeSec = nan(size(sample));
    if size(E,2) >= 2
        candidateTime = double(E(:,2));
        secZero = sample ./ double(Fs);
        good = isfinite(candidateTime) & isfinite(secZero) & sample ~= 0;
        tol = max(0.01, 2 ./ max(double(Fs), eps));
        if nnz(good) > 0 && median(abs(candidateTime(good) - secZero(good)), 'omitnan') <= tol
            eveTimeSec = candidateTime;
        end
    end

    code = [];
    for c = size(E,2):-1:2
        x = double(E(:,c));
        finiteX = x(isfinite(x));
        if isempty(finiteX)
            continue;
        end
        nonzero = finiteX(abs(finiteX) > eps);
        if isempty(nonzero)
            continue;
        end
        integerLike = median(abs(nonzero - round(nonzero)), 'omitnan') < 1e-6;
        timeLike = c == 2 && any(isfinite(eveTimeSec));
        if integerLike && ~timeLike
            code = x;
            break;
        end
    end
    if isempty(code)
        if size(E,2) >= 3
            code = double(E(:,3));
        else
            code = ones(size(sample));
        end
    end

    keep = isfinite(sample) & isfinite(code) & sample ~= 0 & code ~= 0;
    sample = sample(keep);
    code = code(keep);
    eveTimeSec = eveTimeSec(keep);
end

function [timeSec, firstUsed, source] = samples_to_seconds(sample, Fs, firstSample, nSamplesRaw, durationSec, eveTimeSec)
    sample = double(sample(:));
    Fs = double(Fs);
    if isempty(Fs) || isnan(Fs) || Fs <= 0
        Fs = 1000;
    end
    if nargin < 6 || isempty(eveTimeSec)
        eveTimeSec = nan(size(sample));
    else
        eveTimeSec = double(eveTimeSec(:));
    end

    secHeader = (sample - double(firstSample)) ./ Fs;
    secZero = sample ./ Fs;

    scoreFile = in_range_score(eveTimeSec, durationSec, nSamplesRaw, Fs);
    scoreHeader = in_range_score(secHeader, durationSec, nSamplesRaw, Fs);
    scoreZero = in_range_score(secZero, durationSec, nSamplesRaw, Fs);

    fileGood = isfinite(eveTimeSec) & isfinite(secZero);
    tol = max(0.01, 2 ./ max(Fs, eps));
    fileMatchesZero = nnz(fileGood) > 0 && median(abs(eveTimeSec(fileGood) - secZero(fileGood)), 'omitnan') <= tol;

    if fileMatchesZero && scoreFile >= max(scoreHeader, scoreZero)
        timeSec = eveTimeSec;
        firstUsed = 0;
        source = 'eve time column';
    elseif scoreHeader > scoreZero
        timeSec = secHeader;
        firstUsed = double(firstSample);
        source = 'sample minus first_samp';
    else
        timeSec = secZero;
        firstUsed = 0;
        source = 'sample over Fs';
    end
end

function score = in_range_score(t, durationSec, nSamplesRaw, Fs)
    if isfinite(durationSec) && durationSec > 0
        score = sum(t >= -1e-6 & t <= durationSec + 1e-6);
    elseif isfinite(nSamplesRaw) && nSamplesRaw > 0
        dur = nSamplesRaw / Fs;
        score = sum(t >= -1e-6 & t <= dur + 1e-6);
    else
        score = sum(isfinite(t) & t >= 0);
    end
end

function rawFile = find_matching_raw_file(base, searchDirs, sourceFile)
    rawFile = '';
    if nargin < 3
        sourceFile = '';
    end
    if isempty(base)
        return;
    end
    base = char(base);
    base0 = clean_base_for_raw_lookup(base);

    sourceDir = '';
    if ~isempty(sourceFile)
        sourceDir = fileparts(char(string(sourceFile)));
    end

    baseCandidates = unique({base0, regexprep(base0, '_DS$', ''), regexprep(base0, '_raw$', '')}, 'stable');
    directRoots = [{sourceDir}; searchDirs(:)];
    for d = 1:numel(directRoots)
        root = char(string(directRoots{d}));
        if isempty(root) || ~exist(root, 'dir')
            continue;
        end
        for b = 1:numel(baseCandidates)
            b0 = baseCandidates{b};
            if isempty(b0)
                continue;
            end
            candidates = {fullfile(root, [b0 '.fif']), fullfile(root, [b0 '.fif.gz'])};
            for c = 1:numel(candidates)
                if exist(candidates{c}, 'file') == 2
                    rawFile = candidates{c};
                    return;
                end
            end
        end
    end

    for d = 1:numel(searchDirs)
        root = searchDirs{d};
        if ~exist(root, 'dir')
            continue;
        end
        for b = 1:numel(baseCandidates)
            b0 = baseCandidates{b};
            if isempty(b0)
                continue;
            end
            pats = unique({[b0 '.fif'], [b0 '.fif.gz'], [b0 '*raw*.fif'], ...
                [b0 '*raw*.fif.gz'], [b0 '*fif*'], ['*' b0 '*fif*']}, 'stable');
            for p = 1:numel(pats)
                L = dir(fullfile(root, '**', pats{p}));
                L = L(~[L.isdir]);
                if ~isempty(L)
                    rawFile = choose_best_raw_hit(L, b0);
                    return;
                end
            end
        end
    end
end

function base0 = clean_base_for_raw_lookup(base)
    base0 = char(base);
    base0 = regexprep(base0, '\.fif$', '');
    base0 = regexprep(base0, '\.gz$', '');
    base0 = regexprep(base0, '-annot$', '');
    base0 = regexprep(base0, '-eve$', '');
    base0 = regexprep(base0, '_eve$', '');
    base0 = regexprep(base0, '_ReviewerFinal.*$', '');
    base0 = regexprep(base0, '_reviewed_1111_2222$', '');
    base0 = regexprep(base0, '_interactive_reviewed_listed_table_.*$', '');
    base0 = regexprep(base0, '_interactive_reviewed_reviewed_.*$', '');
    base0 = regexprep(base0, '_interactive_reviewed$', '');
    base0 = regexprep(base0, '_model_candidates.*$', '');
    base0 = regexprep(base0, '_classic_.*$', '');
    base0 = regexprep(base0, '_spk_DS$', '');
    base0 = regexprep(base0, '_nospk_DS$', '');
    base0 = regexprep(base0, '_no_spk_DS$', '');
    base0 = regexprep(base0, '_nospike_DS$', '');
    base0 = regexprep(base0, '_final$', '');
    base0 = regexprep(base0, '_reviewed$', '');
end

function rawFile = choose_best_raw_hit(L, base)
    names = string({L.name});
    score = zeros(numel(L), 1);
    score = score + 10 * contains(names, base);
    score = score + 5  * contains(lower(names), 'ecgclean');
    score = score + 3  * contains(lower(names), '_raw');
    score = score - 10 * contains(lower(names), '-eve');
    score = score - 10 * contains(lower(names), '-annot');
    [~, idx] = max(score);
    rawFile = fullfile(L(idx).folder, L(idx).name);
end

function [Fs, firstSample, nSamplesRaw, durationSec, source] = read_raw_timing(rawFile, opts)
    Fs = opts.fallbackFs;
    firstSample = opts.fallbackFirstSample;
    nSamplesRaw = NaN;
    durationSec = NaN;
    source = 'fallback';

    if isempty(rawFile) || ~exist(rawFile, 'file') || exist('ft_read_header','file') ~= 2
        return;
    end

    try
        hdr = ft_read_header(rawFile);
        if isfield(hdr, 'Fs') && ~isempty(hdr.Fs)
            Fs = double(hdr.Fs);
        end
        if isfield(hdr, 'nSamples') && ~isempty(hdr.nSamples)
            nSamplesRaw = double(hdr.nSamples);
            durationSec = nSamplesRaw ./ Fs;
        end
        [firstSample, firstPath] = get_first_sample_from_header(hdr, Fs);
        source = ['ft_read_header:' char(firstPath)];
    catch ME
        warning('Could not read raw header for %s\n%s', rawFile, ME.message);
    end
end

function [firstSample, sourcePath] = get_first_sample_from_header(hdr, Fs)
    firstSample = 0;
    sourcePath = "fallback_zero";
    paths = {
        {'orig','raw','first_samp'}
        {'orig','info','first_samp'}
        {'orig','first_samp'}
        {'FirstSample'}
        {'firstSample'}
        };
    for c = 1:numel(paths)
        try
            val = hdr;
            path = paths{c};
            for p = 1:numel(path)
                val = val.(path{p});
            end
            if isnumeric(val) && isscalar(val) && isfinite(val) && abs(double(val) - double(Fs)) > eps
                firstSample = double(val);
                sourcePath = strjoin(string(path), '.');
                return;
            end
        catch
        end
    end
end

function reviewer = infer_reviewer_from_path(fn)
    [parent, ~, ~] = fileparts(fn);
    [~, parentName, ~] = fileparts(parent);
    known = ["Adi","Josh","Manoj","Pradeep"];
    hit = find(strcmpi(parentName, known), 1, 'first');
    if isempty(hit)
        reviewer = string('');
    else
        reviewer = known(hit);
    end
end

function base = infer_base_from_filename(fn)
    [~, nm, ~] = fileparts(fn);
    base = char(nm);
    base = regexprep(base, '-annot$', '');
    base = regexprep(base, '-eve$', '');
    base = regexprep(base, '_eve$', '');
    base = regexprep(base, '_reviewed_1111_2222$', '');
    base = regexprep(base, '_interactive_reviewed_listed_table_.*$', '');
    base = regexprep(base, '_interactive_reviewed_reviewed_.*$', '');
    base = regexprep(base, '_interactive_reviewed$', '');
    base = regexprep(base, '_model_candidates.*$', '');
    base = regexprep(base, '_classic_.*$', '');
    base = regexprep(base, '_spk_DS$', '');
    base = regexprep(base, '_nospk_DS$', '');
    base = regexprep(base, '_no_spk_DS$', '');
    base = regexprep(base, '_nospike_DS$', '');
    base = regexprep(base, '_final$', '');
    base = regexprep(base, '_reviewed$', '');
end

function t = get_best_time_from_table(T)
    t = [];
    names = lower(regexprep(T.Properties.VariableNames, '[^a-zA-Z0-9]', ''));
    keys = {'eventtimesec','timesec','time','gftime','gfpt','gftimecorrected','modelt','modeltime'};
    idx = find_name(names, keys);
    if isempty(idx)
        return;
    end
    t = col_to_double(T{:, idx});
end

function s = get_optional_string_column(T, keys)
    s = [];
    names = lower(regexprep(T.Properties.VariableNames, '[^a-zA-Z0-9]', ''));
    idx = find_name(names, keys);
    if isempty(idx)
        return;
    end
    s = string(T{:, idx});
end

function x = get_optional_numeric_column(T, keys)
    x = [];
    names = lower(regexprep(T.Properties.VariableNames, '[^a-zA-Z0-9]', ''));
    idx = find_name(names, keys);
    if isempty(idx)
        return;
    end
    x = col_to_double(T{:, idx});
end

function idx = find_name(names, keys)
    idx = [];
    keys = lower(regexprep(keys, '[^a-zA-Z0-9]', ''));
    for k = 1:numel(keys)
        hit = find(strcmp(names, keys{k}), 1, 'first');
        if ~isempty(hit)
            idx = hit;
            return;
        end
    end
    for k = 1:numel(keys)
        hit = find(contains(names, keys{k}), 1, 'first');
        if ~isempty(hit)
            idx = hit;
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

function T = append_table(T, Ti)
    if isempty(Ti)
        return;
    end
    if isempty(T)
        T = Ti;
    else
        T = [T; Ti]; %#ok<AGROW>
    end
end

function y = safe_div(a, b)
    if b == 0 || isnan(b)
        y = NaN;
    else
        y = a ./ b;
    end
end