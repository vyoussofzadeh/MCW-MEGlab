function RunLog = Step11a_Run_Detectors_For_Reviewer_Final_Raws(optsIn)
%% ------------------------------------------------------------------------
% Step11a_Run_Detectors_For_Reviewer_Final_Raws.m
%
% Run detector-level candidates on the same raw FIF files that have
% reviewer-final annotations/events from Step10. This creates a fair
% detector-level comparison set: classic rules and CNN candidate generation
% are run on the same reviewed recordings, then Step11b scores detected
% events against reviewer-final events.
%
% Typical use:
%   opts = struct();
%   opts.runClassic = true;
%   opts.runCnnBase = true;
%   Step11a_Run_Detectors_For_Reviewer_Final_Raws(opts);
%
% Outputs:
%   detector_level/classic_mr3_z6/*.mat, *.csv, *.eve
%   detector_level/cnn_base_step5_gt75/*.mat, *.csv
%   detector_level/Step11a_detector_run_log.csv
%   detector_level/Step11a_detector_run_log.mat
% -------------------------------------------------------------------------

if nargin < 1 || isempty(optsIn)
    optsIn = struct();
end
opts = default_opts(optsIn);

if ~exist(opts.outRoot, 'dir')
    mkdir(opts.outRoot);
end

if ~isempty(opts.ftRoot) && exist(opts.ftRoot, 'dir')
    addpath(opts.ftRoot);
    ft_defaults;
end

Runs = load_reviewed_raw_runs(opts);
if isempty(Runs)
    searchList = char(strjoin(string(opts.rawSearchDirs), sprintf('\n  ')));
    error(['No reviewed raw files found. Step10 output was checked, but no usable raw FIF paths were found.' newline ...
        'Validation MAT: %s' newline ...
        'Reviewed-files CSV: %s' newline ...
        'Raw search roots:' newline '  %s'], ...
        opts.validationEventMat, opts.reviewedFilesCsv, searchList);
end

Runs = unique_raw_runs(Runs);
if isfinite(opts.maxFiles)
    Runs = Runs(1:min(height(Runs), opts.maxFiles), :);
end

fprintf('\nStep11a detector-level candidate generation\n');
fprintf('Reviewed raw files to process: %d\n', height(Runs));
fprintf('Output root:\n%s\n\n', opts.outRoot);

RunLog = table();

for rr = 1:height(Runs)
    rawFile = char(Runs.RawFile(rr));
    base = char(Runs.Base(rr));
    fprintf('\n[%d/%d] %s\n', rr, height(Runs), base);
    fprintf('Raw: %s\n', rawFile);

    if ~isfile(rawFile)
        RunLog = append_log(RunLog, base, rawFile, 'raw', '', '', false, 'missing raw file', NaN);
        warning('Raw file not found: %s', rawFile);
        if opts.stopOnError, error('Stopping because opts.stopOnError=true.'); end
        continue;
    end

    if opts.runClassic
        outDir = fullfile(opts.outRoot, opts.classicOutSubdir);
        if ~exist(outDir, 'dir'), mkdir(outDir); end
        [RunLog, ok] = run_classic_one(RunLog, rawFile, base, outDir, opts);
        if ~ok && opts.stopOnError
            error('Stopping after classic detector failure for %s.', base);
        end
    end

    if opts.runCnnBase
        outDir = fullfile(opts.outRoot, opts.cnnBaseOutSubdir);
        if ~exist(outDir, 'dir'), mkdir(outDir); end
        [RunLog, ok] = run_cnn_one(RunLog, rawFile, base, opts.baseModelFile, ...
            'CNN_BaseStep5_gt75', outDir, opts);
        if ~ok && opts.stopOnError
            error('Stopping after CNN base detector failure for %s.', base);
        end
    end

    if opts.runCnnStep8j
        outDir = fullfile(opts.outRoot, opts.cnnStep8jOutSubdir);
        if ~exist(outDir, 'dir'), mkdir(outDir); end
        [RunLog, ok] = run_cnn_one(RunLog, rawFile, base, opts.step8jModelFile, ...
            'CNN_Step8j_gt75', outDir, opts);
        if ~ok && opts.stopOnError
            error('Stopping after CNN Step8j detector failure for %s.', base);
        end
    end
end

logCsv = fullfile(opts.outRoot, 'Step11a_detector_run_log.csv');
logMat = fullfile(opts.outRoot, 'Step11a_detector_run_log.mat');
writetable(RunLog, logCsv, 'FileType', 'text', 'Delimiter', ',');
save(logMat, 'RunLog', 'opts');

fprintf('\nStep11a complete.\n');
fprintf('Saved:\n  %s\n  %s\n', logCsv, logMat);
fprintf('\nNext step:\n  Step11b_Evaluate_Detector_Level_Reviewer_Final\n');
end

%% ======================== Local Functions ================================

function opts = default_opts(optsIn)
opts = struct();

opts.validationEventMat = '/MEG_data/AHW_SpikeAnalysis/Processed/reviewer_validation/Validation_Event_Set.mat';
opts.reviewedFilesCsv = '/MEG_data/AHW_SpikeAnalysis/Processed/reviewer_validation/Validation_reviewed_files.csv';
opts.outRoot = '/MEG_data/AHW_SpikeAnalysis/Processed/reviewer_validation/detector_level';
opts.rawSearchDirs = {
    '/MEG_data/AHW_SpikeAnalysis/Reviewer/data/sss'
    '/MEG_data/AHW_SpikeAnalysis/MEG_data/sss'
    '/MEG_data/AHW_SpikeAnalysis/MEG_data'
    '/MEG_data/epilepsy'
    };


opts.ftRoot = '/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022';
opts.stopOnError = false;
opts.overwrite = false;
opts.maxFiles = inf;

% Classic settings. These mirror the MEGclinic dialog defaults shown during
% review; change classicZThresh if you want a z=5 run instead.
opts.runClassic = true;
opts.classicOutSubdir = 'classic_mr3_z6';
opts.classicSpikeBand = [5 50];
opts.classicStatsWinSec = 2;
opts.classicStatsWinType = 'global';
opts.classicZThresh = 6;
opts.classicMinIntervalSec = 0.20;
opts.classicPrecision = 'single';
opts.classicUseReviewBandAmplitude = false;

% CNN settings. The base model path is the original Step5 model. If running
% on a server where this path is not mounted, set opts.baseModelFile locally.
opts.runCnnBase = true;
opts.cnnBaseOutSubdir = 'cnn_base_step5_gt75';
opts.baseModelFile = '/data/MEG/Research/SpikeDetection/DL_model/Step5_lowmem_CNN1D_bp5_50_m250_p500_20260604_134703.mat';

opts.runCnnStep8j = false;
opts.cnnStep8jOutSubdir = 'cnn_step8j_gt75';
opts.step8jModelFile = '/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500/Step8j_model_feedback_round03_human_autofb_background_multiepoch_conservative_finetuned.mat';

opts.modelProbThreshold = 0.75;
opts.modelScanStrideSec = 0.025;
opts.modelMinSeparationSec = 0.150;
opts.modelUseBandpass = true;
opts.modelBpFreq = [5 50];
opts.modelMiniBatchSize = 256;
opts.modelRefineToGfpPeak = true;
opts.modelRefineWinSec = 0.150;
opts.modelUseRefinedTimeForEvent = true;
opts.modelDeduplicateRefinedEvents = true;
opts.modelDuplicateTimeToleranceSec = 0.005;
opts.datasetFileOverride = '';

f = fieldnames(optsIn);
for ii = 1:numel(f)
    opts.(f{ii}) = optsIn.(f{ii});
end
end

function Runs = load_reviewed_raw_runs(opts)
Runs = table();

if ~isempty(opts.validationEventMat) && isfile(opts.validationEventMat)
    S = load(opts.validationEventMat, 'Reviewed', 'Reference');
    if isfield(S, 'Reviewed') && istable(S.Reviewed) && ~isempty(S.Reviewed)
        Runs = valid_raw_runs_from_table(S.Reviewed, opts);
        if ~isempty(Runs)
            return;
        end
        warning('Reviewed table was found, but no valid RawFile paths were usable. Trying Reference table/raw search.');
    end
    if isfield(S, 'Reference') && istable(S.Reference) && ~isempty(S.Reference)
        Runs = valid_raw_runs_from_table(S.Reference, opts);
        if ~isempty(Runs)
            return;
        end
    end
end

if ~isempty(opts.reviewedFilesCsv) && isfile(opts.reviewedFilesCsv)
    R = readtable(opts.reviewedFilesCsv, 'TextType', 'string');
    Runs = valid_raw_runs_from_table(R, opts);
    if ~isempty(Runs)
        return;
    end
end

Runs = scan_reviewed_raw_files(opts.rawSearchDirs);
if ~isempty(Runs)
    warning('No usable raw paths were recovered from Step10 tables; using raw FIF files found under opts.rawSearchDirs.');
end
end

function Runs = scan_reviewed_raw_files(searchDirs)
Runs = table();
RawFile = strings(0, 1);
Reviewer = strings(0, 1);
for d = 1:numel(searchDirs)
    root = searchDirs{d};
    if ~exist(root, 'dir')
        continue;
    end
    L = dir(fullfile(root, '**', '*.fif'));
    L = L(~[L.isdir]);
    if isempty(L)
        continue;
    end
    names = lower(string({L.name}));
    keep = contains(names, 'raw') & ~contains(names, '-eve') & ~contains(names, '-annot') & ...
        ~contains(names, 'headpos') & ~contains(names, 'proj');
    L = L(keep);
    for ii = 1:numel(L)
        rf = string(fullfile(L(ii).folder, L(ii).name));
        RawFile(end+1, 1) = rf; %#ok<AGROW>
        Reviewer(end+1, 1) = reviewer_from_path(rf); %#ok<AGROW>
    end
end
if isempty(RawFile)
    return;
end
Base = arrayfun(@base_from_any_text, RawFile);
Runs = table(Base, Reviewer, RawFile);
[~, ia] = unique(Runs.RawFile, 'stable');
Runs = Runs(ia, :);
end
function Runs = valid_raw_runs_from_table(R, opts)
Runs = table();
if isempty(R) || height(R) == 0
    return;
end

vn = R.Properties.VariableNames;
baseCol = pick_col(vn, {'Base','RunBase','CleanBase','FileBase','DatasetBase','rawBase','basename'});
reviewerCol = pick_col(vn, {'Reviewer','Rater','Reader','ReviewerName'});
rawCol = pick_col(vn, {'RawFile','rawFile','RawFif','rawFif','FifFile','fifFile','FIFFile','FifPath','rawPath','RawPath'});
pathCol = pick_col(vn, {'AnnotFile','AnnotationFile','ReviewerAnnotFile','ReviewerFinalAnnot','ReviewerFinalEve','ReferenceEve','EventFile','EveFile','eveFile'});

Base = strings(height(R), 1);
Reviewer = strings(height(R), 1);
RawFile = strings(height(R), 1);

if ~isempty(baseCol)
    Base = string(R.(baseCol));
elseif ~isempty(rawCol)
    Base = arrayfun(@base_from_any_text, string(R.(rawCol)));
elseif ~isempty(pathCol)
    Base = arrayfun(@base_from_any_text, string(R.(pathCol)));
else
    textCol = first_stringlike_col(R);
    if ~isempty(textCol)
        Base = arrayfun(@base_from_any_text, string(R.(textCol)));
    end
end

if ~isempty(reviewerCol)
    Reviewer = string(R.(reviewerCol));
elseif ~isempty(pathCol)
    Reviewer = arrayfun(@reviewer_from_path, string(R.(pathCol)));
elseif ~isempty(rawCol)
    Reviewer = arrayfun(@reviewer_from_path, string(R.(rawCol)));
end

if ~isempty(rawCol)
    RawFile = string(R.(rawCol));
elseif ~isempty(pathCol)
    RawFile = string(R.(pathCol));
end

for ii = 1:height(R)
    rf = char(string(RawFile(ii)));
    rf = repair_raw_fif_path(rf, Base(ii), Reviewer(ii), opts.rawSearchDirs);
    RawFile(ii) = string(rf);
    if isempty(rf) || ~isfile(rf) || contains(lower(rf), '-annot') || contains(lower(rf), '-eve') || ~contains(lower(rf), '.fif')
        searchBases = unique([Base(ii); base_from_any_text(RawFile(ii)); string(regexprep(char(Base(ii)), '_DS$', ''))], 'stable');
        rf = '';
        for jj = 1:numel(searchBases)
            if strlength(searchBases(jj)) == 0
                continue;
            end
            rf = find_matching_raw_file(char(searchBases(jj)), opts.rawSearchDirs);
            if ~isempty(rf) && isfile(rf)
                break;
            end
        end
        RawFile(ii) = string(rf);
    end
    if strlength(Base(ii)) == 0 && strlength(RawFile(ii)) > 0
        Base(ii) = base_from_any_text(RawFile(ii));
    end
end

Tmp = table(Base, Reviewer, RawFile);
keep = string(Tmp.RawFile) ~= "" & isfile_col(Tmp.RawFile);
if any(keep)
    Runs = Tmp(keep, :);
end
end

function rf = repair_raw_fif_path(rfIn, baseIn, reviewerIn, searchDirs)
rf = char(string(rfIn));
if isempty(rf) || strcmpi(rf, '<missing>')
    rf = '';
    return;
end
rf = strrep(rf, '\', '/');
if isfile(rf)
    return;
end

% Repair malformed paths such as:
% /.../sss/Adi/MEG_data/.../sss/Adi/file.fif/file.fif
starts = strfind(rf, '/MEG_data');
for ii = numel(starts):-1:1
    tail = rf(starts(ii):end);
    idx = regexp(tail, '\.fif(\.gz)?', 'end', 'once');
    if ~isempty(idx)
        cand = tail(1:idx);
        if isfile(cand)
            rf = cand;
            return;
        end
    end
end

base = char(string(baseIn));
if isempty(base) || strcmpi(base, '<missing>')
    base = char(base_from_any_text(rf));
else
    base = char(base_from_any_text(base));
end
reviewer = char(string(reviewerIn));
if isempty(reviewer) || strcmpi(reviewer, '<missing>')
    reviewer = char(reviewer_from_path(rf));
end

baseCandidates = unique({base, regexprep(base, '_DS$', ''), regexprep(base, '_raw$', '')}, 'stable');
for d = 1:numel(searchDirs)
    root = char(string(searchDirs{d}));
    if isempty(root) || ~exist(root, 'dir')
        continue;
    end
    if ~isempty(reviewer)
        roots = {fullfile(root, reviewer), root};
    else
        roots = {root};
    end
    for rr = 1:numel(roots)
        for bb = 1:numel(baseCandidates)
            b0 = baseCandidates{bb};
            if isempty(b0)
                continue;
            end
            candidates = {fullfile(roots{rr}, [b0 '.fif']), fullfile(roots{rr}, [b0 '.fif.gz'])};
            for cc = 1:numel(candidates)
                if isfile(candidates{cc})
                    rf = candidates{cc};
                    return;
                end
            end
        end
    end
end
end
function col = pick_col(vn, candidates)
col = '';
for ii = 1:numel(candidates)
    hit = strcmpi(vn, candidates{ii});
    if any(hit)
        col = vn{find(hit, 1, 'first')};
        return;
    end
end
for ii = 1:numel(vn)
    low = lower(vn{ii});
    for jj = 1:numel(candidates)
        if contains(low, lower(candidates{jj}))
            col = vn{ii};
            return;
        end
    end
end
end

function col = first_stringlike_col(T)
col = '';
for ii = 1:numel(T.Properties.VariableNames)
    v = T.(T.Properties.VariableNames{ii});
    if iscellstr(v) || isstring(v) || ischar(v)
        col = T.Properties.VariableNames{ii};
        return;
    end
end
end

function base = base_from_any_text(x)
x = char(string(x));
if isempty(x) || strcmpi(x, '<missing>')
    base = "";
    return;
end
[~, b, ext] = fileparts(x);
if strcmpi(ext, '.gz')
    [~, b] = fileparts(b);
end
b = regexprep(b, '\.fif$', '');
b = regexprep(b, '\.gz$', '');
b = regexprep(b, '-annot$', '');
b = regexprep(b, '-eve$', '');
b = regexprep(b, '_ReviewerFinal.*$', '');
b = regexprep(b, '_spk_DS$', '');
b = regexprep(b, '_spk$', '');
base = string(b);
end

function reviewer = reviewer_from_path(x)
x = char(string(x));
reviewer = "";
tok = regexp(x, '/sss/([^/]+)/', 'tokens', 'once');
if ~isempty(tok)
    reviewer = string(tok{1});
end
end
function tf = isfile_col(x)
tf = false(size(x));
for ii = 1:numel(x)
    tf(ii) = isfile(char(string(x(ii))));
end
tf = tf(:);
end

function Runs = unique_raw_runs(Runs)
Runs.Base = string(Runs.Base);
Runs.RawFile = string(Runs.RawFile);
if ~ismember('Reviewer', Runs.Properties.VariableNames)
    Runs.Reviewer = repmat("", height(Runs), 1);
else
    Runs.Reviewer = string(Runs.Reviewer);
end

key = string(Runs.Base) + "|" + string(Runs.RawFile);
[~, ia] = unique(key, 'stable');
Runs = Runs(ia, :);
Runs = sortrows(Runs, {'Base','RawFile'});
end

function [RunLog, ok] = run_classic_one(RunLog, rawFile, base, outDir, opts)
detectorName = sprintf('ClassicMR3_z%.1f', opts.classicZThresh);
outMat = find_existing_output(rawFile, outDir, '_classic_*_candidates_refined_full.mat');
if ~isempty(outMat) && ~opts.overwrite
    fprintf('Classic output exists, skipping:\n%s\n', outMat);
    RunLog = append_log(RunLog, base, rawFile, detectorName, outDir, outMat, true, 'skipped existing', 0);
    ok = true;
    return;
end

classicOpts = struct();
classicOpts.ftRoot = opts.ftRoot;
classicOpts.classicSpikeBand = opts.classicSpikeBand;
classicOpts.classicStatsWinSec = opts.classicStatsWinSec;
classicOpts.classicStatsWinType = opts.classicStatsWinType;
classicOpts.classicZThresh = opts.classicZThresh;
classicOpts.classicMinIntervalSec = opts.classicMinIntervalSec;
classicOpts.classicPrecision = opts.classicPrecision;
classicOpts.classicUseReviewBandAmplitude = opts.classicUseReviewBandAmplitude;
classicOpts.useBandpass = true;
classicOpts.bpFreq = opts.classicSpikeBand;

t0 = tic;
try
    outMat = Run_Classic_Spike_Detector_On_One_Raw(rawFile, '', outDir, classicOpts);
    elapsed = toc(t0);
    RunLog = append_log(RunLog, base, rawFile, detectorName, outDir, outMat, true, 'done', elapsed);
    ok = true;
catch ME
    elapsed = toc(t0);
    warning('Classic detector failed for %s:\n%s', rawFile, ME.message);
    RunLog = append_log(RunLog, base, rawFile, detectorName, outDir, '', false, ME.message, elapsed);
    ok = false;
end
end

function [RunLog, ok] = run_cnn_one(RunLog, rawFile, base, modelFile, detectorName, outDir, opts)
if isempty(modelFile) || ~isfile(modelFile)
    msg = sprintf('model file missing: %s', modelFile);
    warning('%s', msg);
    RunLog = append_log(RunLog, base, rawFile, detectorName, outDir, '', false, msg, NaN);
    ok = false;
    return;
end

outMat = find_existing_output(rawFile, outDir, '_model_candidates_*_refined_full.mat');
if ~isempty(outMat) && ~opts.overwrite
    fprintf('%s output exists, skipping:\n%s\n', detectorName, outMat);
    RunLog = append_log(RunLog, base, rawFile, detectorName, outDir, outMat, true, 'skipped existing', 0);
    ok = true;
    return;
end

modelOpts = struct();
modelOpts.probThreshold = opts.modelProbThreshold;
modelOpts.scanStrideSec = opts.modelScanStrideSec;
modelOpts.minSeparationSec = opts.modelMinSeparationSec;
modelOpts.useBandpass = opts.modelUseBandpass;
modelOpts.bpFreq = opts.modelBpFreq;
modelOpts.miniBatchSize = opts.modelMiniBatchSize;
modelOpts.refineToGfpPeak = opts.modelRefineToGfpPeak;
modelOpts.refineWinSec = opts.modelRefineWinSec;
modelOpts.useRefinedTimeForEvent = opts.modelUseRefinedTimeForEvent;
modelOpts.deduplicateRefinedEvents = opts.modelDeduplicateRefinedEvents;
modelOpts.duplicateTimeToleranceSec = opts.modelDuplicateTimeToleranceSec;
if ~isempty(opts.datasetFileOverride)
    modelOpts.datasetFileOverride = opts.datasetFileOverride;
end

t0 = tic;
try
    outMat = Run_Model_On_One_Raw(rawFile, modelFile, outDir, modelOpts);
    elapsed = toc(t0);
    RunLog = append_log(RunLog, base, rawFile, detectorName, outDir, outMat, true, 'done', elapsed);
    ok = true;
catch ME
    elapsed = toc(t0);
    warning('%s detector failed for %s:\n%s', detectorName, rawFile, ME.message);
    RunLog = append_log(RunLog, base, rawFile, detectorName, outDir, '', false, ME.message, elapsed);
    ok = false;
end
end

function outMat = find_existing_output(rawFile, outDir, suffixPattern)
outMat = '';
if ~exist(outDir, 'dir')
    return;
end
rawBase = clean_raw_base_local(rawFile);
L = dir(fullfile(outDir, [rawBase suffixPattern]));
L = L(~[L.isdir]);
if ~isempty(L)
    [~, idx] = max([L.datenum]);
    outMat = fullfile(L(idx).folder, L(idx).name);
end
end

function base = clean_raw_base_local(rawFile)
[~, base, ~] = fileparts(rawFile);
base = regexprep(base, '\.fif$', '');
base = regexprep(base, '\.gz$', '');
base = regexprep(base, '-raw$', '_raw');
end

function rawFile = find_matching_raw_file(base, searchDirs)
rawFile = '';
if isempty(base)
    return;
end
base0 = regexprep(char(base), '_model_candidates.*$', '');
base0 = regexprep(base0, '_classic_.*$', '');
base0 = regexprep(base0, '_interactive_reviewed.*$', '');
base0 = regexprep(base0, '_ReviewerFinal.*$', '');
base0 = regexprep(base0, '_spk_DS$', '');
base0 = regexprep(base0, '_spk$', '');
base0 = regexprep(base0, '-annot$', '');
base0 = regexprep(base0, '-eve$', '');

baseCandidates = unique({base0, regexprep(base0, '_DS$', ''), regexprep(base0, '_raw$', '')}, 'stable');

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
function RunLog = append_log(RunLog, base, rawFile, detectorName, outDir, outMat, ok, status, elapsedSec)
row = table();
row.TimeStamp = string(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
row.Base = string(base);
row.RawFile = string(rawFile);
row.Detector = string(detectorName);
row.OutputDir = string(outDir);
row.OutputMat = string(outMat);
row.Success = logical(ok);
row.Status = string(status);
row.ElapsedSec = double(elapsedSec);

if isempty(RunLog)
    RunLog = row;
else
    RunLog = [RunLog; row]; %#ok<AGROW>
end
end