function Results = Step11b_Evaluate_Detector_Level_Reviewer_Final(optsIn)
%% ------------------------------------------------------------------------
% Step11b_Evaluate_Detector_Level_Reviewer_Final.m
%
% Score detector-level event streams against reviewer-final events. This is
% the fair comparison for "classic detector vs SpikeScout/CNN detector":
% each method first creates candidates from the continuous raw recording,
% then detections are matched to reviewer-final events within a tolerance.
%
% This differs from the Step17/18 candidate-classification analysis, where
% all methods classify the same already-extracted candidate epochs.
%
% Typical use after Step11a:
%   opts = struct();
%   opts.outDir = '/MEG_data/AHW_SpikeAnalysis/Processed/reviewer_validation/detector_level';
%   Step11b_Evaluate_Detector_Level_Reviewer_Final(opts);
%
% Outputs:
%   DetectorLevel_detection_events.csv
%   DetectorLevel_event_matches.csv
%   DetectorLevel_file_summary.csv
%   DetectorLevel_detector_summary.csv
%   DetectorLevel_Validation.mat
%   DetectorLevel_Manuscript_Summary.txt
% -------------------------------------------------------------------------

if nargin < 1 || isempty(optsIn)
    optsIn = struct();
end
opts = default_opts(optsIn);

if ~exist(opts.outDir, 'dir')
    mkdir(opts.outDir);
end

if ~isempty(opts.ftRoot) && exist(opts.ftRoot, 'dir')
    addpath(opts.ftRoot);
    ft_defaults;
end

fprintf('\nStep11b detector-level reviewer-final validation\n');
fprintf('Reference: %s\n', opts.validationEventMat);
fprintf('Match tolerance: %.0f ms\n', opts.matchToleranceSec * 1000);
fprintf('Duplicate merge: %.0f ms\n', opts.mergeDetectionsSec * 1000);

[Reference, Reviewed] = load_reference_tables(opts);
if isempty(Reference)
    error('No reviewer-final reference events found. Run Step10 first or set opts.validationEventMat/referenceEventsCsv.');
end
Reference = normalize_reference_table(Reference);
Reference = drop_reference_header_rows(Reference, opts);

refRuns = unique(Reference(:, {'Reviewer','Base','RawFile'}), 'rows', 'stable');
fprintf('Reference events: %d across %d reviewer-run(s), %d base recording(s).\n', ...
    height(Reference), height(refRuns), numel(unique(Reference.Base)));

detectorSets = normalize_detector_sets(opts);
Detection = table();
Presence = table();

for ii = 1:numel(detectorSets)
    S = detectorSets(ii);
    if ~S.Enabled
        continue;
    end
    fprintf('\nLoading detector set: %s\n', S.Name);
    switch lower(S.Kind)
        case 'mat'
            [D, P] = build_mat_detection_table(S, opts);
        case 'eve'
            [D, P] = build_eve_detection_table(S, opts);
        otherwise
            error('Unknown detector set kind "%s" for %s.', S.Kind, S.Name);
    end
    fprintf('  files=%d | events=%d\n', height(P), height(D));
    Detection = append_table(Detection, D);
    Presence = append_table(Presence, P);
end

if isempty(Presence)
    warning('No detector outputs were found. Saved reference metadata only.');
    Matches = table();
    FileSummary = table();
    DetectorSummary = table();
else
    if ~isempty(Detection) && opts.mergeDetectionsSec > 0
        nBefore = height(Detection);
        Detection = merge_detector_events(Detection, opts.mergeDetectionsSec);
        fprintf('\nMerged duplicate detections: %d -> %d events within %.0f ms.\n', ...
            nBefore, height(Detection), opts.mergeDetectionsSec * 1000);
    end

    [Matches, FileSummary, DetectorSummary] = score_detector_sets(Reference, Detection, Presence, opts);
end

detCsv = fullfile(opts.outDir, 'DetectorLevel_detection_events.csv');
presenceCsv = fullfile(opts.outDir, 'DetectorLevel_detector_presence.csv');
matchCsv = fullfile(opts.outDir, 'DetectorLevel_event_matches.csv');
fileCsv = fullfile(opts.outDir, 'DetectorLevel_file_summary.csv');
sumCsv = fullfile(opts.outDir, 'DetectorLevel_detector_summary.csv');
summaryTxt = fullfile(opts.outDir, 'DetectorLevel_Manuscript_Summary.txt');
outMat = fullfile(opts.outDir, 'DetectorLevel_Validation.mat');

if ~isempty(Detection), writetable(Detection, detCsv, 'FileType', 'text', 'Delimiter', ','); end
if ~isempty(Presence), writetable(Presence, presenceCsv, 'FileType', 'text', 'Delimiter', ','); end
if ~isempty(Matches), writetable(Matches, matchCsv, 'FileType', 'text', 'Delimiter', ','); end
if ~isempty(FileSummary), writetable(FileSummary, fileCsv, 'FileType', 'text', 'Delimiter', ','); end
if ~isempty(DetectorSummary), writetable(DetectorSummary, sumCsv, 'FileType', 'text', 'Delimiter', ','); end

write_manuscript_summary(summaryTxt, DetectorSummary, opts);

Results = struct();
Results.Reference = Reference;
Results.Reviewed = Reviewed;
Results.Detection = Detection;
Results.Presence = Presence;
Results.Matches = Matches;
Results.FileSummary = FileSummary;
Results.DetectorSummary = DetectorSummary;
Results.opts = opts;

save(outMat, '-struct', 'Results', '-v7.3');

fprintf('\nDetector-level summary:\n');
if ~isempty(DetectorSummary)
    disp(DetectorSummary);
end

fprintf('\nSaved:\n');
if ~isempty(Detection), fprintf('  %s\n', detCsv); end
if ~isempty(Presence), fprintf('  %s\n', presenceCsv); end
if ~isempty(Matches), fprintf('  %s\n', matchCsv); end
if ~isempty(FileSummary), fprintf('  %s\n', fileCsv); end
if ~isempty(DetectorSummary), fprintf('  %s\n', sumCsv); end
fprintf('  %s\n  %s\n', summaryTxt, outMat);
fprintf('\nStep11b complete.\n');
end

%% ======================== Settings =======================================

function opts = default_opts(optsIn)
opts = struct();

opts.validationEventMat = '/MEG_data/AHW_SpikeAnalysis/Processed/reviewer_validation/Validation_Event_Set.mat';
opts.referenceEventsCsv = '/MEG_data/AHW_SpikeAnalysis/Processed/reviewer_validation/Validation_reference_events.csv';
opts.reviewedFilesCsv = '/MEG_data/AHW_SpikeAnalysis/Processed/reviewer_validation/Validation_reviewed_files.csv';

opts.outDir = '/MEG_data/AHW_SpikeAnalysis/Processed/reviewer_validation/detector_level';
opts.detectorRoot = opts.outDir;
opts.ftRoot = '/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022';
opts.rawSearchDirs = {
    '/MEG_data/AHW_SpikeAnalysis/Reviewer/data/sss'
    '/MEG_data/AHW_SpikeAnalysis/MEG_data/sss'
    '/MEG_data/AHW_SpikeAnalysis/MEG_data'
    '/MEG_data/epilepsy'
    };

opts.matchToleranceSec = 0.200;
opts.mergeDetectionsSec = 0.050;
opts.countMissingDetectorRunsAsFN = false;
opts.keepEventCodes = [];
opts.dropZeroEventCodeRows = true;
opts.dropZeroTimeHeaderRows = true;

opts.includeOriginalClassicEVE = false;
opts.originalEveDirs = {'/MEG_data/AHW_SpikeAnalysis/MEG_data/sss/Spike_times'};
opts.originalEvePattern = '*.eve';

% Optional filtering if scoring reviewed/feature-annotated MAT files.
opts.featureMinProb = nan;
opts.featureMinSpikeScore = 0.70;
opts.featureMaxArtifactScore = 0.30;
opts.featureMinClassicScore = 0.60;
opts.featureMinTransientScore = nan;
opts.featureMinTemplateScore = nan;
opts.featureMinFocalityScore = nan;
opts.featureMaxExtentChannels = nan;
opts.requireExistingFeatureColumns = false;

opts.detectorSets = [];

f = fieldnames(optsIn);
for ii = 1:numel(f)
    opts.(f{ii}) = optsIn.(f{ii});
end

if isempty(opts.detectorRoot)
    opts.detectorRoot = opts.outDir;
end
end

function sets = normalize_detector_sets(opts)
if ~isempty(opts.detectorSets)
    sets = opts.detectorSets;
    if iscell(sets)
        sets = [sets{:}];
    end
    for ii = 1:numel(sets)
        sets(ii) = fill_detector_set_defaults(sets(ii));
    end
    return;
end

sets = repmat(empty_detector_set(), 0, 1);

sets(end+1) = make_detector_set( ...
    'Classic MR3 z6', 'mat', fullfile(opts.detectorRoot, 'classic_mr3_z6'), ...
    '*_classic_*_candidates_refined_full.mat', 'all', true);

sets(end+1) = make_detector_set( ...
    'CNN Base Step5 gt75', 'mat', fullfile(opts.detectorRoot, 'cnn_base_step5_gt75'), ...
    '*_model_candidates_*_refined_full.mat', 'all', true);

sets(end+1) = make_detector_set( ...
    'CNN Step8j gt75', 'mat', fullfile(opts.detectorRoot, 'cnn_step8j_gt75'), ...
    '*_model_candidates_*_refined_full.mat', 'all', true);

if opts.includeOriginalClassicEVE
    sets(end+1) = make_detector_set( ...
        'Original classic EVE', 'eve', opts.originalEveDirs, opts.originalEvePattern, 'all', true);
end
end

function S = empty_detector_set()
S = struct('Name', '', 'Kind', 'mat', 'Dirs', {{}}, 'Pattern', '', ...
    'Mode', 'all', 'Enabled', true);
end

function S = make_detector_set(name, kind, dirs0, pattern, mode, enabled)
S = empty_detector_set();
S.Name = name;
S.Kind = kind;
if ischar(dirs0) || isstring(dirs0)
    S.Dirs = cellstr(dirs0);
else
    S.Dirs = dirs0;
end
S.Pattern = pattern;
S.Mode = mode;
S.Enabled = enabled;
end

function S = fill_detector_set_defaults(S)
D = empty_detector_set();
f = fieldnames(D);
for ii = 1:numel(f)
    if ~isfield(S, f{ii}) || isempty(S.(f{ii}))
        S.(f{ii}) = D.(f{ii});
    end
end
if ischar(S.Dirs) || isstring(S.Dirs)
    S.Dirs = cellstr(S.Dirs);
end
end

%% ======================== Load Reference =================================

function [Reference, Reviewed] = load_reference_tables(opts)
Reference = table();
Reviewed = table();

if ~isempty(opts.validationEventMat) && isfile(opts.validationEventMat)
    S = load(opts.validationEventMat, 'Reference', 'Reviewed');
    if isfield(S, 'Reference')
        Reference = S.Reference;
    end
    if isfield(S, 'Reviewed')
        Reviewed = S.Reviewed;
    end
end

if isempty(Reference) && ~isempty(opts.referenceEventsCsv) && isfile(opts.referenceEventsCsv)
    Reference = readtable(opts.referenceEventsCsv, 'TextType', 'string');
end

if isempty(Reviewed) && ~isempty(opts.reviewedFilesCsv) && isfile(opts.reviewedFilesCsv)
    Reviewed = readtable(opts.reviewedFilesCsv, 'TextType', 'string');
end
end

function Reference = normalize_reference_table(Reference)
required = {'Base','EventTimeSec'};
for ii = 1:numel(required)
    if ~ismember(required{ii}, Reference.Properties.VariableNames)
        error('Reference table is missing required column: %s', required{ii});
    end
end

Reference.Base = string(Reference.Base);
if ~ismember('Reviewer', Reference.Properties.VariableNames)
    Reference.Reviewer = repmat("", height(Reference), 1);
else
    Reference.Reviewer = string(Reference.Reviewer);
end
if ~ismember('RawFile', Reference.Properties.VariableNames)
    Reference.RawFile = repmat("", height(Reference), 1);
else
    Reference.RawFile = string(Reference.RawFile);
end
if ~ismember('SourceFile', Reference.Properties.VariableNames)
    Reference.SourceFile = repmat("", height(Reference), 1);
else
    Reference.SourceFile = string(Reference.SourceFile);
end
if ~ismember('EventCode', Reference.Properties.VariableNames)
    Reference.EventCode = nan(height(Reference), 1);
end
Reference.EventTimeSec = double(Reference.EventTimeSec);
end

function Reference = drop_reference_header_rows(Reference, opts)
if isempty(Reference) || ~opts.dropZeroTimeHeaderRows
    return;
end
if ~ismember('EventCode', Reference.Properties.VariableNames)
    return;
end
isHeaderLike = isfinite(Reference.EventTimeSec) & abs(Reference.EventTimeSec) < 1e-9 & ...
    (Reference.EventCode == 0 | isnan(Reference.EventCode));
if any(isHeaderLike)
    fprintf('Dropping %d header-like zero-time reference row(s).\n', sum(isHeaderLike));
    Reference = Reference(~isHeaderLike, :);
end
end

%% ======================== Load Detections ================================

function [T, Presence] = build_mat_detection_table(Sdet, opts)
T = table();
Presence = table();
files = list_files_recursive(Sdet.Dirs, Sdet.Pattern);

for ii = 1:numel(files)
    fn = files{ii};
    base = infer_base_from_filename(fn);
    rawFile = '';
    nRows = 0;
    status = "loaded";
    timeSource = "";

    try
        S = load(fn);
    catch ME
        warning('Could not load detector MAT: %s\n%s', fn, ME.message);
        Presence = append_presence(Presence, base, Sdet.Name, 'mat', fn, rawFile, 0, Sdet.Mode, "load failed", "");
        continue;
    end

    if isfield(S, 'rawFile') && ~isempty(S.rawFile)
        rawFile = char(string(S.rawFile));
    else
        rawFile = find_matching_raw_file(base, opts.rawSearchDirs);
    end
    [Fs, firstSample, nSamplesRaw, durationSec, firstSource] = read_raw_timing(rawFile, opts);

    if isfield(S, 'Treviewed') && istable(S.Treviewed)
        Tab = S.Treviewed;
    elseif isfield(S, 'Tfull') && istable(S.Tfull)
        Tab = S.Tfull;
    else
        Presence = append_presence(Presence, base, Sdet.Name, 'mat', fn, rawFile, 0, Sdet.Mode, "no Tfull/Treviewed", "");
        continue;
    end

    nRows = height(Tab);
    if nRows == 0
        Presence = append_presence(Presence, base, Sdet.Name, 'mat', fn, rawFile, 0, Sdet.Mode, "empty table", "");
        continue;
    end

    [t, timeSource] = get_detection_time_from_table(Tab, S, Fs, firstSample, durationSec);
    if isempty(t)
        Presence = append_presence(Presence, base, Sdet.Name, 'mat', fn, rawFile, nRows, Sdet.Mode, "no usable time", "");
        warning('No usable time column found in %s.', fn);
        continue;
    end

    keep = apply_detection_mode(Tab, Sdet.Mode, opts, fn);
    if numel(keep) ~= height(Tab)
        error('Internal filter size mismatch for %s.', fn);
    end

    t = t(keep);
    if isempty(t)
        Presence = append_presence(Presence, base, Sdet.Name, 'mat', fn, rawFile, 0, Sdet.Mode, "filtered empty", timeSource);
        continue;
    end

    sample = get_optional_numeric_column(Tab, {'eventSampleLocal','refinedSampleLocal','modelCenterSampleLocal','eventSample','sample'});
    if isempty(sample), sample = nan(height(Tab), 1); end
    sample = sample(keep);

    score = get_optional_numeric_column(Tab, {'probSpike','prob','pSpike','modelProb','spikeScore','classicZ'});
    if isempty(score), score = nan(height(Tab), 1); end
    score = score(keep);

    label = get_optional_string_column(Tab, {'autoFeedbackLabel','autoFB','pseudoLabel','autoLabel','reviewLabel','review'});
    if isempty(label), label = repmat("", height(Tab), 1); end
    label = label(keep);

    idxAll = find(keep);
    n = numel(t);
    Ti = table();
    Ti.Base = repmat(string(base), n, 1);
    Ti.Detector = repmat(string(Sdet.Name), n, 1);
    Ti.SourceKind = repmat("mat", n, 1);
    Ti.Reviewer = repmat("", n, 1);
    Ti.SourceFile = repmat(string(fn), n, 1);
    Ti.RawFile = repmat(string(rawFile), n, 1);
    Ti.EventIndex = idxAll(:);
    Ti.EventSample = double(sample(:));
    Ti.EventCode = nan(n, 1);
    Ti.EventTimeSec = double(t(:));
    Ti.Fs = repmat(double(Fs), n, 1);
    Ti.FirstSampleHeader = repmat(double(firstSample), n, 1);
    Ti.FirstSampleUsed = repmat(double(firstSample), n, 1);
    Ti.FirstSampleSource = repmat(string(firstSource), n, 1);
    Ti.Score = double(score(:));
    Ti.Label = string(label(:));
    Ti.TimeSource = repmat(string(timeSource), n, 1);
    Ti.Mode = repmat(string(Sdet.Mode), n, 1);

    T = append_table(T, Ti);
    Presence = append_presence(Presence, base, Sdet.Name, 'mat', fn, rawFile, n, Sdet.Mode, status, timeSource);
end
end

function [T, Presence] = build_eve_detection_table(Sdet, opts)
T = table();
Presence = table();
files = list_files_recursive(Sdet.Dirs, Sdet.Pattern);

for ii = 1:numel(files)
    fn = files{ii};
    base = infer_base_from_filename(fn);
    rawFile = find_matching_raw_file(base, opts.rawSearchDirs);
    [Fs, firstSample, nSamplesRaw, durationSec, firstSource] = read_raw_timing(rawFile, opts);

    try
        E = read_eve_numeric(fn);
    catch ME
        warning('Could not read detector EVE: %s\n%s', fn, ME.message);
        Presence = append_presence(Presence, base, Sdet.Name, 'eve', fn, rawFile, 0, Sdet.Mode, "read failed", "");
        continue;
    end

    if isempty(E)
        Presence = append_presence(Presence, base, Sdet.Name, 'eve', fn, rawFile, 0, Sdet.Mode, "empty file", "");
        continue;
    end

    sample = E(:,1);
    if size(E,2) >= 4
        code = E(:,end);
    elseif size(E,2) >= 3
        code = E(:,3);
    else
        code = ones(size(sample));
    end

    keep = true(size(code));
    if opts.dropZeroEventCodeRows
        keep = keep & round(code) ~= 0;
    end
    if ~isempty(opts.keepEventCodes)
        keep = keep & ismember(round(code), opts.keepEventCodes);
    end
    if ~all(keep)
        sample = sample(keep);
        code = code(keep);
    end

    if isempty(sample)
        Presence = append_presence(Presence, base, Sdet.Name, 'eve', fn, rawFile, 0, Sdet.Mode, "filtered empty", "");
        continue;
    end

    [timeSec, firstUsed] = samples_to_seconds(sample, Fs, firstSample, nSamplesRaw, durationSec);

    n = numel(sample);
    Ti = table();
    Ti.Base = repmat(string(base), n, 1);
    Ti.Detector = repmat(string(Sdet.Name), n, 1);
    Ti.SourceKind = repmat("eve", n, 1);
    Ti.Reviewer = repmat("", n, 1);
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
    Ti.Score = nan(n, 1);
    Ti.Label = repmat("", n, 1);
    Ti.TimeSource = repmat("eve sample converted to local seconds", n, 1);
    Ti.Mode = repmat(string(Sdet.Mode), n, 1);

    T = append_table(T, Ti);
    Presence = append_presence(Presence, base, Sdet.Name, 'eve', fn, rawFile, n, Sdet.Mode, "loaded", "eve sample");
end
end

function keep = apply_detection_mode(Tab, mode, opts, fn)
keep = true(height(Tab), 1);
mode = lower(strtrim(string(mode)));

switch mode
    case "all"
        return;

    case "auto-spike"
        autoLabel = get_optional_string_column(Tab, {'autoFeedbackLabel','autoFB','pseudoLabel','autoLabel'});
        reviewLabel = get_optional_string_column(Tab, {'reviewLabel','review','humanLabel'});
        if ~isempty(autoLabel)
            a = lower(strtrim(autoLabel));
            keep = a == "auto-spike" | a == "spike" | a == "hard-tp";
        elseif ~isempty(reviewLabel)
            r = lower(strtrim(reviewLabel));
            keep = r == "spike";
        else
            warning('No auto/review label column in %s; using all rows.', fn);
        end

    case "reviewed-spike"
        reviewLabel = get_optional_string_column(Tab, {'reviewLabel','review','humanLabel'});
        if isempty(reviewLabel)
            warning('No review label column in %s; using all rows.', fn);
        else
            keep = lower(strtrim(reviewLabel)) == "spike";
        end

    case "feature-rule"
        keep = apply_feature_rule(Tab, opts, fn);

    otherwise
        error('Unknown detector MAT mode: %s', mode);
end
end

function keep = apply_feature_rule(Tab, opts, fn)
keep = true(height(Tab), 1);

keep = apply_min_rule(keep, Tab, {'probSpike','prob','pSpike','modelProb'}, opts.featureMinProb, 'model probability', opts, fn);
keep = apply_min_rule(keep, Tab, {'spikeScore'}, opts.featureMinSpikeScore, 'spike score', opts, fn);
keep = apply_max_rule(keep, Tab, {'artifactScore','artifactPenalty'}, opts.featureMaxArtifactScore, 'artifact score', opts, fn);
keep = apply_min_rule(keep, Tab, {'classicTransientScore','classicShapeScore','classicScore'}, opts.featureMinClassicScore, 'classic shape', opts, fn);
keep = apply_min_rule(keep, Tab, {'transientZScore','transientScore'}, opts.featureMinTransientScore, 'transient z', opts, fn);
keep = apply_min_rule(keep, Tab, {'templateScore','templateCorr','tpl'}, opts.featureMinTemplateScore, 'template score', opts, fn);
keep = apply_min_rule(keep, Tab, {'focalityScore','foc'}, opts.featureMinFocalityScore, 'focality', opts, fn);
keep = apply_max_rule(keep, Tab, {'spatialExtentChannels','extentChannels','nActiveChannels'}, opts.featureMaxExtentChannels, 'extent channels', opts, fn);
end

function keep = apply_min_rule(keep, Tab, keys, threshold, label, opts, fn)
if isempty(threshold) || ~isfinite(threshold)
    return;
end
x = get_optional_numeric_column(Tab, keys);
if isempty(x)
    msg = sprintf('Missing %s column in %s.', label, fn);
    if opts.requireExistingFeatureColumns
        error('%s', msg);
    else
        warning('%s Criterion skipped.', msg);
        return;
    end
end
keep = keep & x >= threshold;
end

function keep = apply_max_rule(keep, Tab, keys, threshold, label, opts, fn)
if isempty(threshold) || ~isfinite(threshold)
    return;
end
x = get_optional_numeric_column(Tab, keys);
if isempty(x)
    msg = sprintf('Missing %s column in %s.', label, fn);
    if opts.requireExistingFeatureColumns
        error('%s', msg);
    else
        warning('%s Criterion skipped.', msg);
        return;
    end
end
keep = keep & x <= threshold;
end

function Presence = append_presence(Presence, base, detector, kind, sourceFile, rawFile, nEvents, mode, status, timeSource)
row = table();
row.Base = string(base);
row.Detector = string(detector);
row.SourceKind = string(kind);
row.SourceFile = string(sourceFile);
row.RawFile = string(rawFile);
row.NEvents = double(nEvents);
row.Mode = string(mode);
row.Status = string(status);
row.TimeSource = string(timeSource);
if isempty(Presence)
    Presence = row;
else
    Presence = [Presence; row]; %#ok<AGROW>
end
end

%% ======================== Scoring ========================================

function [Matches, FileSummary, DetectorSummary] = score_detector_sets(Reference, Detection, Presence, opts)
detectors = unique(Presence.Detector, 'stable');
refRuns = unique(Reference(:, {'Reviewer','Base','RawFile'}), 'rows', 'stable');

Matches = table();
FileSummary = table();
summaryRows = {};

durationCache = containers.Map('KeyType', 'char', 'ValueType', 'double');

for dd = 1:numel(detectors)
    detName = detectors(dd);
    Dd = table();
    if ~isempty(Detection)
        Dd = Detection(Detection.Detector == detName, :);
    end
    Pd = Presence(Presence.Detector == detName, :);
    basesPresent = unique(Pd.Base, 'stable');

    TP = 0; FP = 0; FN = 0; refN = 0; detN = 0; totalDur = 0;
    nRunsScored = 0; nRunsMissing = 0; nRunsZeroDet = 0;

    for rr = 1:height(refRuns)
        reviewer = string(refRuns.Reviewer(rr));
        base = string(refRuns.Base(rr));
        rawFile = string(refRuns.RawFile(rr));
        Rb = Reference(Reference.Base == base & Reference.Reviewer == reviewer, :);
        Db = table();
        if ~isempty(Dd)
            Db = Dd(Dd.Base == base, :);
        end

        hasOutput = ismember(base, basesPresent);
        if ~hasOutput && isempty(Db)
            nRunsMissing = nRunsMissing + 1;
            if ~opts.countMissingDetectorRunsAsFN
                FileSummary = append_file_summary(FileSummary, reviewer, base, rawFile, detName, height(Rb), 0, ...
                    NaN, NaN, height(Rb), true, NaN);
                continue;
            end
        end

        durSec = get_duration_for_run(rawFile, Rb, durationCache, opts);
        totalDur = totalDur + durSec;
        nRunsScored = nRunsScored + 1;
        if isempty(Db)
            nRunsZeroDet = nRunsZeroDet + 1;
        end

        [Mb, stats] = match_one_reviewer_run(Rb, Db, detName, reviewer, opts.matchToleranceSec);
        Matches = append_table(Matches, Mb);

        TP = TP + stats.TP;
        FP = FP + stats.FP;
        FN = FN + stats.FN;
        refN = refN + height(Rb);
        detN = detN + height(Db);

        FileSummary = append_file_summary(FileSummary, reviewer, base, rawFile, detName, height(Rb), height(Db), ...
            stats.TP, stats.FP, stats.FN, false, durSec);
    end

    sens = safe_div(TP, TP + FN);
    ppv = safe_div(TP, TP + FP);
    f1 = safe_div(2 * sens * ppv, sens + ppv);
    fpPerMin = safe_div(FP, totalDur / 60);

    summaryRows(end+1,:) = {char(detName), nRunsScored, nRunsMissing, nRunsZeroDet, ...
        refN, detN, height(Dd), TP, FP, FN, sens, ppv, f1, fpPerMin, totalDur/60, ...
        opts.matchToleranceSec, opts.mergeDetectionsSec, opts.countMissingDetectorRunsAsFN}; %#ok<AGROW>
end

DetectorSummary = cell2table(summaryRows, 'VariableNames', ...
    {'Detector','NRunsScored','NRunsMissing','NRunsWithZeroDetections', ...
    'NReference','NDetectedReviewerRunWeighted','NUniqueDetectedEvents', ...
    'TP','FP','FN','Sensitivity','Precision','F1','FP_per_min','TotalDurationMin', ...
    'ToleranceSec','MergeSec','CountMissingRunsAsFN'});
end

function [M, stats] = match_one_reviewer_run(R, D, detName, reviewer, tolSec)
M = table();
stats = struct('TP', 0, 'FP', 0, 'FN', 0);

nR = height(R);
nD = height(D);
if nR == 0 && nD == 0
    return;
end

pairRows = {};
for i = 1:nR
    if isempty(D)
        continue;
    end
    dt = abs(D.EventTimeSec - R.EventTimeSec(i));
    hits = find(dt <= tolSec);
    for h = 1:numel(hits)
        j = hits(h);
        pairRows(end+1,:) = {i, j, dt(j)}; %#ok<AGROW>
    end
end

matchedR = false(nR, 1);
matchedD = false(nD, 1);

if ~isempty(pairRows)
    P = cell2table(pairRows, 'VariableNames', {'RefIdx','DetIdx','AbsDt'});
    P = sortrows(P, 'AbsDt');
    for pp = 1:height(P)
        ri = P.RefIdx(pp);
        di = P.DetIdx(pp);
        if ~matchedR(ri) && ~matchedD(di)
            matchedR(ri) = true;
            matchedD(di) = true;
            M = append_table(M, make_match_row(R(ri,:), D(di,:), detName, reviewer, 'TP', ...
                D.EventTimeSec(di) - R.EventTimeSec(ri)));
        end
    end
end

for di = find(~matchedD)'
    M = append_table(M, make_match_row(table(), D(di,:), detName, reviewer, 'FP', NaN));
end
for ri = find(~matchedR)'
    M = append_table(M, make_match_row(R(ri,:), table(), detName, reviewer, 'FN', NaN));
end

stats.TP = sum(matchedR);
stats.FP = sum(~matchedD);
stats.FN = sum(~matchedR);
end

function row = make_match_row(R, D, detName, reviewer, outcome, dtSec)
if ~isempty(R)
    base = R.Base;
    refReviewer = R.Reviewer;
    refTime = R.EventTimeSec;
    refFile = R.SourceFile;
    refCode = R.EventCode;
else
    base = D.Base;
    refReviewer = reviewer;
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
    detTimeSource = D.TimeSource;
else
    detTime = NaN;
    detFile = string('');
    detCode = NaN;
    detScore = NaN;
    detLabel = string('');
    detTimeSource = string('');
end

row = table();
row.Reviewer = string(refReviewer);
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
row.DetTimeSource = string(detTimeSource);
row.RefFile = string(refFile);
row.DetFile = string(detFile);
end

function FileSummary = append_file_summary(FileSummary, reviewer, base, rawFile, detector, nRef, nDet, tp, fp, fn, missing, durationSec)
row = table();
row.Reviewer = string(reviewer);
row.Base = string(base);
row.RawFile = string(rawFile);
row.Detector = string(detector);
row.NReference = double(nRef);
row.NDetected = double(nDet);
row.TP = double(tp);
row.FP = double(fp);
row.FN = double(fn);
row.MissingDetectorOutput = logical(missing);
row.DurationSec = double(durationSec);
if isempty(FileSummary)
    FileSummary = row;
else
    FileSummary = [FileSummary; row]; %#ok<AGROW>
end
end

function durSec = get_duration_for_run(rawFile, Rb, durationCache, opts)
rawFile = char(string(rawFile));
if ~isempty(rawFile) && isKey(durationCache, rawFile)
    durSec = durationCache(rawFile);
    return;
end

durSec = NaN;
if ~isempty(rawFile)
    [~, ~, ~, durationSec, ~] = read_raw_timing(rawFile, opts);
    durSec = durationSec;
end

if ~isfinite(durSec) || durSec <= 0
    if ~isempty(Rb) && ismember('EventTimeSec', Rb.Properties.VariableNames)
        t = Rb.EventTimeSec;
        t = t(isfinite(t));
        if ~isempty(t)
            durSec = max(t) - min(t);
        end
    end
end

if ~isfinite(durSec) || durSec <= 0
    durSec = NaN;
end

if ~isempty(rawFile)
    durationCache(rawFile) = durSec;
end
end

%% ======================== Time Handling ==================================

function [t, source] = get_detection_time_from_table(Tab, S, Fs, firstSample, durationSec)
t = [];
source = "";

% Best path for SpikeScout CNN outputs: local recording seconds, already
% corrected for GFP snapping if useRefinedTimeForEvent was enabled.
[x, nm] = get_first_numeric_column(Tab, {'eventTimeLocalSec'});
if ~isempty(x)
    t = x;
    source = nm;
    return;
end

% Local sample columns avoid the eventTimeSec absolute-time ambiguity.
[x, nm] = get_first_numeric_column(Tab, {'refinedSampleLocal','eventSampleLocal','gfpPeakSampleLocal','modelCenterSampleLocal'});
if ~isempty(x)
    t = (double(x) - 1) ./ Fs;
    source = [char(nm) ' / Fs'];
    return;
end

[x, nm] = get_first_numeric_column(Tab, {'gfpPeakTimeLocalSec','modelCenterTimeSec'});
if ~isempty(x)
    t = x;
    source = nm;
    return;
end

% If only absolute sample is available, subtract first_samp from the header.
[x, nm] = get_first_numeric_column(Tab, {'eventSample','sample'});
if ~isempty(x) && isfinite(firstSample)
    t = (double(x) - double(firstSample)) ./ Fs;
    source = [char(nm) ' minus first_samp'];
    return;
end

[x, nm] = get_first_numeric_column(Tab, {'eventTimeSec','timeSec','time','gfpTimeSec','modelTimeSec'});
if ~isempty(x)
    t = x;
    if isfinite(durationSec) && durationSec > 0 && median(t, 'omitnan') > durationSec + 1 && isfinite(firstSample)
        t = t - double(firstSample) ./ Fs;
        source = [char(nm) ' converted from absolute seconds'];
    else
        source = nm;
    end
    return;
end

if isfield(S, 'eventSampleLocal')
    t = (double(S.eventSampleLocal(:)) - 1) ./ Fs;
    source = "eventSampleLocal variable / Fs";
end
end

function [x, name] = get_first_numeric_column(T, keys)
x = [];
name = "";
names = lower(regexprep(T.Properties.VariableNames, '[^a-zA-Z0-9]', ''));
keysNorm = lower(regexprep(keys, '[^a-zA-Z0-9]', ''));
for k = 1:numel(keysNorm)
    hit = find(strcmp(names, keysNorm{k}), 1, 'first');
    if ~isempty(hit)
        x = col_to_double(T{:, hit});
        name = string(T.Properties.VariableNames{hit});
        return;
    end
end
for k = 1:numel(keysNorm)
    hit = find(contains(names, keysNorm{k}), 1, 'first');
    if ~isempty(hit)
        x = col_to_double(T{:, hit});
        name = string(T.Properties.VariableNames{hit});
        return;
    end
end
end

%% ======================== Duplicate Merge ================================

function Detection = merge_detector_events(Detection, mergeSec)
if isempty(Detection) || mergeSec <= 0
    return;
end

groups = unique(strcat(Detection.Detector, "|", Detection.Base), 'stable');
Tout = table();

for gg = 1:numel(groups)
    key = groups(gg);
    idx = find(strcat(Detection.Detector, "|", Detection.Base) == key);
    Dg = Detection(idx, :);
    [~, ord] = sort(Dg.EventTimeSec);
    Dg = Dg(ord, :);

    keep = false(height(Dg), 1);
    used = false(height(Dg), 1);
    for ii = 1:height(Dg)
        if used(ii)
            continue;
        end
        cluster = find(abs(Dg.EventTimeSec - Dg.EventTimeSec(ii)) <= mergeSec & ~used);
        if isempty(cluster)
            cluster = ii;
        end
        scores = Dg.Score(cluster);
        if all(isnan(scores))
            best = cluster(1);
        else
            [~, imax] = max(scores);
            best = cluster(imax);
        end
        keep(best) = true;
        used(cluster) = true;
    end
    Tout = append_table(Tout, Dg(keep, :));
end

Detection = Tout;
end

%% ======================== Raw / EVE Helpers ==============================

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

function [timeSec, firstUsed] = samples_to_seconds(sample, Fs, firstSample, nSamplesRaw, durationSec)
sample = double(sample(:));
Fs = double(Fs);
if isempty(Fs) || isnan(Fs) || Fs <= 0
    Fs = 1000;
end

secHeader = (sample - double(firstSample)) ./ Fs;
secZero = sample ./ Fs;

scoreHeader = in_range_score(secHeader, durationSec, nSamplesRaw, Fs);
scoreZero = in_range_score(secZero, durationSec, nSamplesRaw, Fs);

if scoreZero > scoreHeader
    timeSec = secZero;
    firstUsed = 0;
else
    timeSec = secHeader;
    firstUsed = double(firstSample);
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

function [Fs, firstSample, nSamplesRaw, durationSec, source] = read_raw_timing(rawFile, opts)
Fs = 1000;
firstSample = 0;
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

function rawFile = find_matching_raw_file(base, searchDirs)
rawFile = '';
if isempty(base)
    return;
end
base = char(base);
base0 = regexprep(base, '_model_candidates.*$', '');
base0 = regexprep(base0, '_classic_.*$', '');
base0 = regexprep(base0, '_interactive_reviewed.*$', '');

pats = unique({[base0 '.fif'], [base0 '.fif.gz'], [base0 '*raw*.fif'], ...
    [base0 '*raw*.fif.gz'], [base0 '*fif*'], ['*' base0 '*fif*']}, 'stable');

for d = 1:numel(searchDirs)
    root = searchDirs{d};
    if ~exist(root, 'dir')
        continue;
    end
    for p = 1:numel(pats)
        L = dir(fullfile(root, '**', pats{p}));
        L = L(~[L.isdir]);
        if ~isempty(L)
            rawFile = choose_best_raw_hit(L, base0);
            return;
        end
    end
end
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

%% ======================== Generic Helpers ================================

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

function s = get_optional_string_column(T, keys)
s = [];
names = lower(regexprep(T.Properties.VariableNames, '[^a-zA-Z0-9]', ''));
idx = find_name(names, keys);
if isempty(idx)
    return;
end
s = string(T{:, idx});
s = s(:);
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
if isempty(b) || b == 0 || isnan(b)
    y = NaN;
else
    y = a ./ b;
end
end

function write_manuscript_summary(fn, DetectorSummary, opts)
fid = fopen(fn, 'w');
if fid < 0
    warning('Could not write summary text: %s', fn);
    return;
end
c = onCleanup(@() fclose(fid)); %#ok<NASGU>

fprintf(fid, 'Detector-level reviewer-final validation\n');
fprintf(fid, 'Match tolerance: %.3f sec\n', opts.matchToleranceSec);
fprintf(fid, 'Duplicate merge window: %.3f sec\n', opts.mergeDetectionsSec);
fprintf(fid, 'Missing detector outputs counted as FN: %d\n\n', double(opts.countMissingDetectorRunsAsFN));

if isempty(DetectorSummary)
    fprintf(fid, 'No detector summaries available.\n');
    return;
end

for ii = 1:height(DetectorSummary)
    detLabel = char(string(DetectorSummary.Detector(ii)));
    fprintf(fid, '%s: reviewer-runs scored=%d, missing=%d, reference=%d, detected=%d, TP=%d, FP=%d, FN=%d, sensitivity=%.3f, precision=%.3f, F1=%.3f, FP/min=%.2f\n', ...
        detLabel, DetectorSummary.NRunsScored(ii), DetectorSummary.NRunsMissing(ii), ...
        DetectorSummary.NReference(ii), DetectorSummary.NDetectedReviewerRunWeighted(ii), ...
        DetectorSummary.TP(ii), DetectorSummary.FP(ii), DetectorSummary.FN(ii), ...
        DetectorSummary.Sensitivity(ii), DetectorSummary.Precision(ii), DetectorSummary.F1(ii), ...
        DetectorSummary.FP_per_min(ii));
end
end
