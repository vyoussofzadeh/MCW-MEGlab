%% ------------------------------------------------------------------------
% Step1_Recreate_Manoj_CandidateLabels.m
%
% Recreate Manoj's meta_files + Spike/NoSpike .mat files using:
%   *_spk_DS.eve   = full threshold-detector candidate events
%   *-annot.fif    = reviewer accepted spikes from MNE browser
%   *.fif          = continuous MEG file
%
% Label rule:
%   candidate matched to annotation within opts.acceptMatchToleranceSec -> spike
%   candidate not matched                                           -> no-spike
%
% Output events are saved as: trials x time x channels
% -------------------------------------------------------------------------

clc; clear;

%% ======================== USER SETTINGS =================================

opts.ftRoot = '/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022';
opts.assignCsv = '/MEG_data/AHW_SpikeAnalysis/Review_sheet/review_assignments - Manoj_10-23-2026.csv';
opts.outRoot = '/MEG_data/AHW_SpikeAnalysis/Processed/Spike-NoSpike_Mat_files_candidateRejected';

opts.searchDirs = {
    '/MEG_data/AHW_SpikeAnalysis/MEG_data/sss'
    '/MEG_data/AHW_SpikeAnalysis/MEG_data/sss/Spike_times'
    '/MEG_data/AHW_SpikeAnalysis/MEG_data'
    };

% Reviewer-accepted files live under one subfolder per rater, e.g.
% /MEG_data/AHW_SpikeAnalysis/Reviewer/data/sss/Adi/*-eve.fif
opts.reviewerSearchDirs = {
    '/MEG_data/AHW_SpikeAnalysis/Reviewer/data/sss'
    '/MEG_data/AHW_SpikeAnalysis/Reviewer/data'
    '/MEG_data/AHW_SpikeAnalysis/Reviewer'
    };

opts.raters = {'Manoj'};
opts.targetFs = 200;
opts.epochWinSec = [-0.500 1.025];
opts.keepFirstNChannels = 306;
opts.useSingle = true;

opts.acceptMatchToleranceSec = 0.050;
opts.acceptedAnnotDescriptions = {};   % empty = use all annotation labels
opts.pythonExe = '/usr/local/Anaconda/bin/python'; % optional genuine-annotation fallback only

opts.makeRandomNoSpike = false;         % rejected candidates are preferred
opts.nRandomNoSpikePerSpike = 0.25;
opts.excludeAroundSpikeSec = 1.0;
opts.minNoSpikeSeparationSec = 1.0;

opts.overwrite = true;
opts.dryRun = false;
opts.preflightOnly = false;  % true = only check candidate/reviewer file paths, no FIF loading/saving

rng(20260119);

%% ======================== INITIALIZE =====================================

if exist(opts.ftRoot, 'dir')
    addpath(opts.ftRoot);
    ft_defaults;
else
    error('FieldTrip folder not found: %s', opts.ftRoot);
end

% MEG Clinic uses this native MATLAB reader even for files named -annot.fif.
% Python is needed only if the accepted file is a genuine annotation FIF
% that the event reader cannot read, or the MATLAB toolbox is unavailable.
if ~opts.preflightOnly
    if exist('mne_read_events', 'file') ~= 2
        matlabMneRoots = {fullfile(opts.ftRoot, 'external', 'mne'), ...
            '/MEG_data/MEG_Tools/mne'};
        for mr = 1:numel(matlabMneRoots)
            if exist(fullfile(matlabMneRoots{mr}, 'mne_read_events.m'), 'file') == 2
                addpath(matlabMneRoots{mr});
                break;
            end
        end
    end
    if exist('mne_read_events', 'file') == 2
        fprintf('Accepted-event reader: MATLAB %s\n', which('mne_read_events'));
    else
        opts.pythonExe = resolve_python_with_mne(opts.pythonExe);
    end
end

if ~isfile(opts.assignCsv)
    error('Missing assignment CSV: %s', opts.assignCsv);
end
if ~exist(opts.outRoot, 'dir')
    mkdir(opts.outRoot);
end

for r = 1:numel(opts.raters)
    raterDir = fullfile(opts.outRoot, opts.raters{r});
    metaDir = fullfile(raterDir, 'meta_files');
    if ~exist(raterDir, 'dir'), mkdir(raterDir); end
    if ~exist(metaDir, 'dir'), mkdir(metaDir); end
end

% Older MATLAB releases do not support readtable(...,'VariableNamingRule',...).
% Resolve columns by normalized names so both the original CSV headings and
% MATLAB-modified headings (for example DateReviewedPh3) are accepted.
Tassign = readtable(opts.assignCsv);
fileNameCol = resolve_table_var(Tassign, 'FileName');
fullPathCol = resolve_table_var(Tassign, 'FullPath');
if isempty(fileNameCol)
    error('Assignment CSV is missing column: FileName');
end
if isempty(fullPathCol)
    error('Assignment CSV is missing column: FullPath');
end

reviewerCols = {};
reviewDateCols = {};
for physicianNumber = 1:3
    reviewerCol = resolve_table_var(Tassign, ...
        sprintf('Physician%d', physicianNumber));
    if isempty(reviewerCol)
        continue;
    end
    reviewDateCol = resolve_table_var(Tassign, ...
        sprintf('DateReviewed Ph %d', physicianNumber));
    if isempty(reviewDateCol)
        error('Assignment CSV is missing completion column for %s.', ...
            reviewerCol);
    end
    reviewerCols{end+1} = reviewerCol; %#ok<SAGROW>
    reviewDateCols{end+1} = reviewDateCol; %#ok<SAGROW>
end
if isempty(reviewerCols)
    error('Assignment CSV has no Physician1, Physician2, or Physician3 column.');
end
fprintf('Reviewer assignment columns: %s\n', strjoin(reviewerCols, ', '));

fprintf('Loaded assignment CSV: %d rows\n', height(Tassign));
Log = {};
PreflightLog = {};

%% ======================== MAIN LOOP ======================================

for i = 1:height(Tassign)
    
    rowFile = get_table_str(Tassign, i, fullPathCol);
    rowName = get_table_str(Tassign, i, fileNameCol);
    
    candidateEve = find_candidate_eve(rowFile, rowName, opts.searchDirs);
    if isempty(candidateEve)
        warning('Missing candidate *_spk_DS.eve for row %d: %s', i, rowName);
        continue;
    end
    
    [~, candBase] = fileparts(candidateEve);
    runBase = canonical_base(candBase);
    
    rawFile = find_first(opts.searchDirs, {[runBase '.fif'], [runBase '.fif.gz'], [runBase '*raw*.fif'], [runBase '*fif*']});
    if isempty(rawFile)
        warning('Missing raw FIF for %s', runBase);
        continue;
    end
    
    reviewers = cell(1, numel(reviewerCols));
    manojReviewComplete = false;
    for rc = 1:numel(reviewerCols)
        reviewers{rc} = get_table_str(Tassign, i, reviewerCols{rc});
        if strcmpi(strtrim(reviewers{rc}), 'Manoj')
            if ismember(reviewDateCols{rc}, Tassign.Properties.VariableNames)
                reviewStatus = lower(strtrim(get_table_str( ...
                    Tassign, i, reviewDateCols{rc})));
                manojReviewComplete = manojReviewComplete || ...
                    (~isempty(reviewStatus) && ...
                    ~any(strcmp(reviewStatus, ...
                    {'no','0','false','na','n/a'})));
            else
                warning('Missing completion column %s; skipping %s.', ...
                    reviewDateCols{rc}, runBase);
            end
        end
    end
    reviewers = unique(reviewers, 'stable');
    reviewers = reviewers(~cellfun(@isempty, reviewers));
    reviewers = intersect(reviewers, opts.raters, 'stable');
    if isempty(reviewers)
        warning('No valid reviewers for %s', runBase);
        continue;
    end
    if ~manojReviewComplete
        fprintf('Skipping incomplete Manoj review: %s\n', runBase);
        continue;
    end
    
    fprintf('\n====================================================\n');
    fprintf('Row %d/%d: %s\n', i, height(Tassign), runBase);
    fprintf('Candidate EVE: %s\n', candidateEve);
    fprintf('Raw FIF:       %s\n', rawFile);
    fprintf('Reviewers:     %s\n', strjoin(reviewers, ', '));
    
    if opts.preflightOnly
        for rr = 1:numel(reviewers)
            rater = reviewers{rr};
            annotFile = find_annotation(runBase, rater, opts.reviewerSearchDirs);
            fprintf('Preflight %s / %s\n', runBase, rater);
            fprintf('  candidate: %s\n', candidateEve);
            fprintf('  raw:       %s\n', rawFile);
            fprintf('  accepted:  %s\n', annotFile);
            PreflightLog(end+1,:) = {runBase, rater, candidateEve, rawFile, annotFile, ~isempty(candidateEve), ~isempty(rawFile), ~isempty(annotFile)}; %#ok<SAGROW>
        end
        continue;
    end
    
    try
        [x, chanLabels, Fs, hdrInfo] = load_meg_matrix(rawFile, opts);
    catch ME
        warning('Could not load MEG file:\n%s\n%s', rawFile, ME.message);
        continue;
    end
    
    nData = size(x,2);
    nPre = round(abs(opts.epochWinSec(1)) * Fs);
    nPost = round(abs(opts.epochWinSec(2)) * Fs);
    tsec = (-nPre:nPost) ./ Fs;
    
    [candRawSample, candCode] = read_eve_file_numeric(candidateEve);
    candCenterAll = map_event_samples_auto(candRawSample, hdrInfo, Fs, nData);
    validCandidate = candCenterAll > nPre & candCenterAll <= (nData - nPost);
    
    candCenter = candCenterAll(validCandidate);
    candRaw = candRawSample(validCandidate);
    candCodeValid = candCode(validCandidate);
    
    fprintf('Candidates: %d | valid epochs: %d\n', numel(candRawSample), numel(candCenter));
    for rr = 1:numel(reviewers)
        
        rater = reviewers{rr};
        %         annotFile = find_annotation(runBase, rater, opts.searchDirs);
        annotFile = find_annotation(runBase, rater, opts.reviewerSearchDirs);
        if isempty(annotFile)
            warning('Missing reviewer -annot.fif or -eve.fif for %s / %s', runBase, rater);
            continue;
        end
        fprintf('Reviewer accepted file %s: %s\n', rater, annotFile);
        
        
        try
            Tann = read_reviewer_accepted_events(rawFile, annotFile, hdrInfo, opts);
        catch ME
            error('Step1:AcceptedReadFailed', ...
                ['FAILED accepted read for %s / %s.\n', ...
                'Stopping before Step4 can rebuild from older outputs.\n%s'], ...
                runBase, rater, ME.message);
        end
        %         try
        %             Tann = read_annotations_with_python_mne(rawFile, annotFile, opts);
        %         catch ME
        %             warning('Could not read reviewer accepted events for %s / %s:\n%s', runBase, rater, ME.message);
        %             continue;
        %         end
        
        if isempty(Tann) || height(Tann) == 0
            acceptedCenter = [];
        else
            acceptedCenter = round(double(Tann.onset_sec(:)) .* Fs) + 1;
            acceptedCenter = acceptedCenter(isfinite(acceptedCenter) & ...
                acceptedCenter >= 1 & acceptedCenter <= nData);
            if isempty(acceptedCenter)
                error('Step1:InvalidAcceptedTimes', ...
                    ['The accepted file has %d events, but none maps into %s. ', ...
                    'Check onset timing; refusing to label every candidate negative.'], ...
                    height(Tann), runBase);
            end
        end
        
        tolSamp = round(opts.acceptMatchToleranceSec * Fs);
        [isSpike, matchedAccepted, matchErr] = match_candidates(candCenter, acceptedCenter, tolSamp);
        
        spikeCenter = candCenter(isSpike);
        spikeRaw = candRaw(isSpike);
        spikeCode = candCodeValid(isSpike);
        
        noCenter = candCenter(~isSpike);
        noRaw = candRaw(~isSpike);
        noCode = candCodeValid(~isSpike);
        
        if opts.makeRandomNoSpike
            nRand = max(1, round(numel(spikeCenter) * opts.nRandomNoSpikePerSpike));
            randCenter = pick_random_background(nData, nRand, spikeCenter, nPre, nPost, Fs, opts);
            noCenter = [noCenter(:); randCenter(:)];
            noRaw = [noRaw(:); nan(numel(randCenter),1)];
            noCode = [noCode(:); zeros(numel(randCenter),1)];
        end
        
        [spikeEvents, keptSpike] = extract_epochs(x, spikeCenter, nPre, nPost, opts.useSingle);
        spikeCenter = spikeCenter(keptSpike);
        spikeRaw = spikeRaw(keptSpike);
        spikeCode = spikeCode(keptSpike);
        
        [noEvents, keptNo] = extract_epochs(x, noCenter, nPre, nPost, opts.useSingle);
        noCenter = noCenter(keptNo);
        noRaw = noRaw(keptNo);
        noCode = noCode(keptNo);
        
        fprintf('%s labels: spike=%d | rejected-candidate no-spike=%d\n', rater, size(spikeEvents,1), size(noEvents,1));
        
        raterDir = fullfile(opts.outRoot, rater);
        metaDir = fullfile(raterDir, 'meta_files');
        outSpike = fullfile(raterDir, [runBase '_spike_events.mat']);
        outNoSpike = fullfile(raterDir, [runBase '_nospike_events.mat']);
        outMeta = fullfile(metaDir, sprintf('%s_%s_meta_data.txt', runBase, rater));
        
        if ~opts.overwrite && isfile(outSpike) && isfile(outNoSpike) && isfile(outMeta)
            fprintf('Already exists, skipping %s / %s\n', rater, runBase);
            continue;
        end
        
        Tmeta = table();
        Tmeta.candidate_index = (1:numel(candCenterAll))';
        Tmeta.sample_raw = candRawSample(:);
        Tmeta.sample_ds = candCenterAll(:);
        Tmeta.time_sec = double(candCenterAll(:)-1) ./ Fs;
        Tmeta.code = candCode(:);
        Tmeta.valid_epoch = validCandidate(:);
        Tmeta.review_label = nan(numel(candCenterAll),1);
        Tmeta.matched_accepted_index = nan(numel(candCenterAll),1);
        Tmeta.match_error_samp = nan(numel(candCenterAll),1);
        Tmeta.match_error_sec = nan(numel(candCenterAll),1);
        
        validRows = find(validCandidate);
        Tmeta.review_label(validRows) = double(isSpike(:));
        Tmeta.matched_accepted_index(validRows) = matchedAccepted(:);
        Tmeta.match_error_samp(validRows) = matchErr(:);
        Tmeta.match_error_sec(validRows) = double(matchErr(:)) ./ Fs;
        
        if ~opts.dryRun
            if ~exist(metaDir, 'dir')
                mkdir(metaDir);
            end
            
            writetable(Tmeta, outMeta, 'FileType','text', 'Delimiter','\t');
            fprintf('Saved meta: %s\n', outMeta);
        end
        
        %         if ~opts.dryRun
        %             writetable(Tmeta, outMeta, 'FileType','text', 'Delimiter','\t');
        %         end
        
        events = spikeEvents;
        metas = make_metas(Fs, tsec, opts, chanLabels, runBase, rater, rawFile, candidateEve, annotFile, outMeta, ...
            spikeRaw, spikeCenter, spikeCode, ones(numel(spikeCenter),1), 'spike_from_accepted_annotation', Tann);
        if ~opts.dryRun
            save(outSpike, 'events', 'metas', '-v7.3');
        end
        
        events = noEvents;
        metas = make_metas(Fs, tsec, opts, chanLabels, runBase, rater, rawFile, candidateEve, annotFile, outMeta, ...
            noRaw, noCenter, noCode, zeros(numel(noCenter),1), 'nospike_rejected_candidate', Tann);
        if ~opts.dryRun
            save(outNoSpike, 'events', 'metas', '-v7.3');
        end
        
        Log(end+1,:) = {rater, runBase, candidateEve, annotFile, rawFile, outMeta, outSpike, outNoSpike, ...
            numel(candRawSample), sum(validCandidate), height(Tann), size(spikeEvents,1), size(noEvents,1)}; %#ok<SAGROW>
    end
end

if opts.preflightOnly
    if ~isempty(PreflightLog)
        Tpre = cell2table(PreflightLog, 'VariableNames', {'Base','Rater','CandidateEveFile','RawFile','AcceptedFile','HasCandidate','HasRaw','HasAccepted'});
        disp(Tpre);
        preFile = fullfile(opts.outRoot, ['Step1_preflight_paths_' datestr(now,'yyyymmdd_HHMMSS') '.csv']);
        if ~exist(opts.outRoot, 'dir'), mkdir(opts.outRoot); end
        writetable(Tpre, preFile);
        fprintf('\nSaved preflight path report: %s\n', preFile);
    else
        fprintf('\nPreflight found no rows.\n');
    end
    return;
end

%% ======================== SAVE LOG =======================================

if ~isempty(Log)
    Tlog = cell2table(Log, 'VariableNames', ...
        {'Rater','Base','CandidateEveFile','AnnotFile','RawFile','MetaFile','SpikeMat','NoSpikeMat', ...
        'NCandidates','NValidCandidates','NAcceptedAnnotations','NSpikeSaved','NNoSpikeSaved'});
    disp(Tlog);
    logFile = fullfile(opts.outRoot, ['candidate_annotation_step1_log_' datestr(now,'yyyymmdd_HHMMSS') '.csv']);
    if ~opts.dryRun
        writetable(Tlog, logFile);
        fprintf('\nSaved log: %s\n', logFile);
    end
else
    fprintf('\nNo files were generated.\n');
end

%% ======================== LOCAL FUNCTIONS ================================

function actualName = resolve_table_var(T, requestedName)
% Resolve a table variable across MATLAB releases that apply different
% conversions to CSV headings containing spaces or punctuation.
actualName = '';
names = T.Properties.VariableNames;

idx = find(strcmp(names, requestedName), 1, 'first');
if ~isempty(idx)
    actualName = names{idx};
    return;
end

target = regexprep(lower(char(requestedName)), '[^a-z0-9]', '');
normalized = cell(size(names));
for jj = 1:numel(names)
    normalized{jj} = regexprep(lower(char(names{jj})), '[^a-z0-9]', '');
end
idx = find(strcmp(normalized, target));
if numel(idx) == 1
    actualName = names{idx};
elseif numel(idx) > 1
    error('Multiple assignment columns match %s: %s', ...
        requestedName, strjoin(names(idx), ', '));
end
end

function s = get_table_str(T, row, colName)
v = T.(colName);
if iscell(v), s = v{row};
elseif isstring(v), s = v(row);
elseif iscategorical(v), s = char(v(row));
else, s = v(row);
end
s = char(string(s));
s = strtrim(s);
if strcmpi(s,'<missing>') || strcmpi(s,'missing') || strcmpi(s,'nan'), s = ''; end
end

function base = canonical_base(base)
base = char(string(base));
base = regexprep(base, '_spk_DS$', '');
base = regexprep(base, '-annot$', '');
base = regexprep(base, '-eve$', '');
end
function f = find_candidate_eve(rowFile, rowName, searchDirs)
f = '';

% Prefer the full threshold-detector candidate file. Do not blindly use an
% arbitrary assignment .eve because older tables may point to accepted spikes.
if ~isempty(rowFile) && isfile(rowFile) && endsWith(rowFile, '_spk_DS.eve')
    f = rowFile;
    return;
end
if ~isempty(rowName) && isfile(rowName) && endsWith(rowName, '_spk_DS.eve')
    f = rowName;
    return;
end

seed = rowName; if isempty(seed), seed = rowFile; end
[~, b] = fileparts(seed);
rb = canonical_base(b);
f = find_first(searchDirs, {[rb '_spk_DS.eve'], [rb '*_spk_DS.eve']});
if isempty(f)
    f = find_first(searchDirs, {[rb '*.eve']});
end
end

function f = find_annotation(runBase, rater, searchDirs)
f = '';

% Accepted reviewer files must come from that reviewer's own folder.
% If an older caller passes MEG_data search dirs, replace them with reviewer roots.
if ~any(contains(string(searchDirs), '/Reviewer/'))
    searchDirs = {
        '/MEG_data/AHW_SpikeAnalysis/Reviewer/data/sss'
        '/MEG_data/AHW_SpikeAnalysis/Reviewer/data'
        '/MEG_data/AHW_SpikeAnalysis/Reviewer'
        };
end

dirs = cell(numel(searchDirs), 1);
for ii = 1:numel(searchDirs)
    root = searchDirs{ii};
    [~, lastPart] = fileparts(root);
    if strcmpi(lastPart, rater)
        dirs{ii} = root;
    else
        dirs{ii} = fullfile(root, rater);
    end
end

annotPatterns = {[runBase '-annot.fif'], [runBase '*-annot.fif'], [runBase '*' rater '*annot*.fif'], [rater '*' runBase '*annot*.fif']};
f = find_first(dirs, annotPatterns);
if ~isempty(f), return; end

eventPatterns = {[runBase '-eve.fif'], [runBase '*-eve.fif'], [runBase '*' rater '*eve*.fif'], [rater '*' runBase '*eve*.fif']};
f = find_first(dirs, eventPatterns);
if ~isempty(f), return; end

fprintf('Searched reviewer-specific dirs for %s / %s:\n', runBase, rater);
for ii = 1:numel(dirs)
    fprintf('  %s\n', dirs{ii});
end
fprintf('Tried event pattern: %s\n', [runBase '-eve.fif']);
end

function f = find_first(searchDirs, patterns)
f = '';
for d = 1:numel(searchDirs)
    root = searchDirs{d};
    if ~exist(root, 'dir'), continue; end
    for p = 1:numel(patterns)
        L = dir(fullfile(root, '**', patterns{p}));
        if ~isempty(L)
            f = fullfile(L(1).folder, L(1).name);
            return;
        end
    end
end
end

function [sample, code] = read_eve_file_numeric(eveFile)
fid = fopen(eveFile, 'r');
if fid < 0, error('Cannot open file: %s', eveFile); end
C = {};
while true
    line = fgetl(fid);
    if ~ischar(line), break; end
    line = strtrim(line);
    if isempty(line) || startsWith(line, '#'), continue; end
    nums = sscanf(line, '%f');
    if isempty(nums), continue; end
    C{end+1,1} = nums(:)';
end
fclose(fid);
if isempty(C), sample = []; code = []; return; end
maxLen = max(cellfun(@numel, C));
M = nan(numel(C), maxLen);
for i = 1:numel(C), M(i,1:numel(C{i})) = C{i}; end
sample = M(:,1);
if size(M,2) >= 3, code = M(:,3);
elseif size(M,2) >= 2, code = M(:,2);
else, code = ones(size(sample));
end
good = ~isnan(sample);
sample = sample(good); code = code(good); code(isnan(code)) = 1;
end

function [x, chanLabels, Fs, hdrInfo] = load_meg_matrix(rawFile, opts)
hdr = ft_read_header(rawFile);
cfg = [];
cfg.dataset = rawFile;
cfg.continuous = 'yes';
cfg.channel = 'MEG';
data = ft_preprocessing(cfg);
if ~isempty(opts.targetFs) && abs(data.fsample - opts.targetFs) > 1e-6
    cfg = [];
    cfg.resamplefs = opts.targetFs;
    cfg.detrend = 'no';
    cfg.demean = 'no';
    data = ft_resampledata(cfg, data);
end
x = data.trial{1};
chanLabels = data.label(:);
Fs = data.fsample;
if ~isempty(opts.keepFirstNChannels) && size(x,1) > opts.keepFirstNChannels
    x = x(1:opts.keepFirstNChannels,:);
    chanLabels = chanLabels(1:opts.keepFirstNChannels);
end
hdrInfo = struct();
hdrInfo.FsRaw = hdr.Fs;
hdrInfo.nSamplesRaw = hdr.nSamples;
[hdrInfo.firstSample, hdrInfo.firstSampleKnown] = get_first_sample(hdr);
end

function [firstSample, known] = get_first_sample(hdr)
firstSample = 0;
known = true;
% Prefer the original FIFF zero-based sample offset when it is available.
try, firstSample = double(hdr.orig.raw.first_samp); return; catch, end
try, firstSample = double(hdr.orig.first_samp); return; catch, end
if isfield(hdr,'FirstSample'), firstSample = double(hdr.FirstSample); return; end
if isfield(hdr,'firstSample'), firstSample = double(hdr.firstSample); return; end
known = false;
end

function sample_ds = map_event_samples_auto(sampleRaw, hdrInfo, Fs, nData)
sampleRaw = double(sampleRaw(:));
sampleAsData = round(sampleRaw);
eventSec = (sampleRaw - double(hdrInfo.firstSample)) ./ double(hdrInfo.FsRaw);
sampleAsRaw = round(eventSec .* Fs) + 1;
validData = sum(sampleAsData >= 1 & sampleAsData <= nData);
validRaw = sum(sampleAsRaw >= 1 & sampleAsRaw <= nData);
if max(sampleRaw) <= nData && validData >= validRaw
    sample_ds = sampleAsData;
    fprintf('Candidate mapping: direct .eve sample numbers\n');
else
    sample_ds = sampleAsRaw;
    fprintf('Candidate mapping: raw FIF samples -> loaded samples\n');
end
fprintf('Valid direct=%d | valid raw-converted=%d\n', validData, validRaw);
end

function Tann = read_reviewer_accepted_events(rawFile, annotFile, hdrInfo, opts)
% Event FIF is a file format, independent of its -annot.fif filename suffix.
nativeError = 'MATLAB mne_read_events is not on the path.';
if exist('mne_read_events', 'file') == 2
    try
        events = mne_read_events(annotFile);
        nativeError = '';
    catch ME
        nativeError = ME.message;
        % Legacy mne_read_events throws for a valid, empty event block.
        % Only accept it after checking block structure and file completion.
        try
            if is_complete_empty_event_fif(annotFile)
                events = zeros(0,3);
                nativeError = '';
                fprintf('Complete empty event FIF: 0 retained marks in this completed review.\n');
            end
        catch emptyME
            nativeError = sprintf('%s; empty-file verification: %s', ...
                nativeError, emptyME.message);
        end
    end
end
if isempty(nativeError)
    if isempty(events), events = zeros(0,3); end
    if ~isnumeric(events) || size(events,2) ~= 3 || any(~isfinite(events(:)))
        error('Step1:InvalidMatlabEvents', 'MATLAB event reader returned invalid event data.');
    end
    if ~isfield(hdrInfo, 'firstSampleKnown') || ~hdrInfo.firstSampleKnown || ...
            ~isscalar(hdrInfo.firstSample) || ~isfinite(hdrInfo.firstSample) || ...
            ~isscalar(hdrInfo.FsRaw) || ~isfinite(hdrInfo.FsRaw) || hdrInfo.FsRaw <= 0
        error('Step1:UnknownRawClock', ...
            'The raw sampling rate/first-sample offset could not be established safely.');
    end
    raw_sample = double(events(:,1));
    onset_sec = (raw_sample - double(hdrInfo.firstSample)) ./ double(hdrInfo.FsRaw);
    code = double(events(:,3));
    description = repmat({'accepted_event'}, size(events,1), 1);
    Tann = table(raw_sample, onset_sec, code, description);
    if ~isempty(opts.acceptedAnnotDescriptions) && height(Tann) > 0
        keep = false(height(Tann),1);
        for ii = 1:numel(opts.acceptedAnnotDescriptions)
            keep = keep | contains(lower(string(Tann.description)), ...
                lower(string(opts.acceptedAnnotDescriptions{ii})));
        end
        Tann = Tann(keep,:);
    end
    fprintf('Accepted events read in MATLAB: %d\n', height(Tann));
    return;
end

% Preserve support for genuine MNE annotation FIFs without silently treating
% an unsupported/corrupt file as a successfully read zero-spike review.
fprintf('MATLAB event reader could not read this file: %s\n', nativeError);
fprintf('Trying Python/MNE annotation-format fallback.\n');
try
    opts.pythonExe = resolve_python_with_mne(opts.pythonExe);
    Tann = read_annotations_with_python_mne(rawFile, annotFile, opts);
catch ME
    error('Step1:AcceptedReadersFailed', ...
        'MATLAB event reader: %s\nPython/MNE fallback: %s', nativeError, ME.message);
end
end

function tf = is_complete_empty_event_fif(filename)
% A missing event-list tag is a valid zero-event export only in a complete,
% balanced MNE-events block. Never turn an arbitrary read error into negatives.
tf = false;
if exist('fiff_open', 'file') ~= 2 || exist('fiff_read_tag', 'file') ~= 2
    return;
end
[fid, ~, directory] = fiff_open(filename);
closeFile = onCleanup(@() fclose(fid)); %#ok<NASGU>
if isempty(directory), return; end
fseek(fid, 0, 'eof');
fileBytes = ftell(fid);
last = directory(end);
% Standard FIFF end-of-file marker is a zero-length NOP with next = -1.
if directory(1).kind ~= 100 || directory(1).size ~= 20 || ...
        last.kind ~= 108 || last.size ~= 0 || last.pos + 16 ~= fileBytes
    return;
end
fseek(fid, last.pos + 12, 'bof');
nextPointer = fread(fid, 1, 'int32');
if isempty(nextPointer) || nextPointer ~= -1, return; end
blocks = [];
eventBlocks = 0;
for d = 1:numel(directory)
    entry = directory(d);
    if entry.size < 0 || entry.pos < 0 || entry.pos + 16 + entry.size > fileBytes
        return;
    end
    if entry.kind == 104 || entry.kind == 105
        if entry.size ~= 4 || entry.type ~= 3, return; end
        tag = fiff_read_tag(fid, entry.pos);
        if ~isscalar(tag.data) || ~isfinite(double(tag.data)), return; end
        block = double(tag.data);
        if entry.kind == 104
            blocks(end+1) = block; %#ok<AGROW>
            if block == 361, eventBlocks = eventBlocks + 1; end
        else
            if isempty(blocks) || blocks(end) ~= block, return; end
            blocks(end) = [];
        end
    elseif entry.kind == 3561
        % Any nonempty or misplaced event list must not be called empty.
        if entry.size ~= 0 || isempty(blocks) || ~any(blocks == 361)
            return;
        end
    end
end
tf = eventBlocks > 0 && isempty(blocks);
end

function Tann = read_annotations_with_python_mne(rawFile, annotFile, opts)

pyFile = [tempname '.py'];
outCsv = [tempname '.csv'];

fid = fopen(pyFile, 'w');
if fid < 0, error('Could not create temp Python helper.'); end

fprintf(fid, 'import sys, os, csv\n');
fprintf(fid, 'import mne\n');
fprintf(fid, 'raw_file, accepted_file, out_csv = sys.argv[1], sys.argv[2], sys.argv[3]\n');
fprintf(fid, 'raw = mne.io.read_raw_fif(raw_file, preload=False)\n');
fprintf(fid, 'rows = []\n');

% First try reading as event FIF, even if filename says -annot.fif.
fprintf(fid, 'try:\n');
fprintf(fid, '    events = mne.read_events(accepted_file)\n');
fprintf(fid, '    desc = ["accepted_event"] * len(events)\n');
fprintf(fid, 'except Exception as event_error:\n');
fprintf(fid, '    try:\n');
fprintf(fid, '        ann = mne.read_annotations(accepted_file)\n');
fprintf(fid, '        if len(ann) > 0:\n');
fprintf(fid, '            raw.set_annotations(ann)\n');
fprintf(fid, '            events, event_id = mne.events_from_annotations(raw)\n');
fprintf(fid, '            inv = {v:k for k,v in event_id.items()}\n');
fprintf(fid, '            desc = [inv.get(int(c), "") for c in events[:,2]]\n');
fprintf(fid, '        else:\n');
fprintf(fid, '            events, desc = [], []\n');
fprintf(fid, '    except Exception as annotation_error:\n');
fprintf(fid, '        raise RuntimeError("Accepted FIF read failed as events and annotations: " + repr(event_error) + "; " + repr(annotation_error))\n');

fprintf(fid, 'if len(events) > 0:\n');
fprintf(fid, '    onset_sec = (events[:,0] - raw.first_samp) / raw.info["sfreq"]\n');
fprintf(fid, '    rows = [[int(events[i,0]), float(onset_sec[i]), int(events[i,2]), desc[i]] for i in range(len(events))]\n');

fprintf(fid, 'with open(out_csv, "w") as f:\n');
fprintf(fid, '    w = csv.writer(f)\n');
fprintf(fid, '    w.writerow(["raw_sample", "onset_sec", "code", "description"])\n');
fprintf(fid, '    w.writerows(rows)\n');

fclose(fid);

cmd = sprintf('%s %s %s %s %s 2>&1', ...
    quote_system_arg(opts.pythonExe), quote_system_arg(pyFile), ...
    quote_system_arg(rawFile), quote_system_arg(annotFile), ...
    quote_system_arg(outCsv));
[status, msg] = system(cmd);

if exist(pyFile,'file'), delete(pyFile); end

if status ~= 0
    if exist(outCsv,'file'), delete(outCsv); end
    error('Python MNE accepted-event read failed:\n%s', msg);
end

% MATLAB R2018a-safe readtable call: do NOT use TextType.
Tann = readtable(outCsv);

if exist(outCsv,'file'), delete(outCsv); end

if ~isempty(opts.acceptedAnnotDescriptions) && height(Tann) > 0
    keep = false(height(Tann),1);
    for ii = 1:numel(opts.acceptedAnnotDescriptions)
        keep = keep | contains(lower(Tann.description), lower(string(opts.acceptedAnnotDescriptions{ii})));
    end
    Tann = Tann(keep,:);
end

fprintf('Accepted events read: %d\n', height(Tann));

end

function pythonExe = resolve_python_with_mne(preferred)
% Verify required FIF reader APIs; __version__ is optional metadata.
candidates = {};
preferred = strtrim(char(preferred));
if ~isempty(preferred)
    if exist(preferred, 'dir') == 7
        if ispc
            candidates{end+1} = fullfile(preferred, 'python.exe');
        else
            candidates{end+1} = fullfile(preferred, 'python');
            candidates{end+1} = fullfile(preferred, 'python3');
        end
    else
        candidates{end+1} = preferred;
    end
end
explicitPython = strtrim(getenv('SPIKESCOUT_PYTHON'));
if ~isempty(explicitPython), candidates{end+1} = explicitPython; end
for envName = {'CONDA_PREFIX', 'VIRTUAL_ENV'}
    envRoot = strtrim(getenv(envName{1}));
    if isempty(envRoot), continue; end
    if ispc
        candidates{end+1} = fullfile(envRoot, 'python.exe');
    else
        candidates{end+1} = fullfile(envRoot, 'bin', 'python');
    end
end
if ~ispc
    candidates{end+1} = '/usr/local/miniconda3/bin/python';
    % MNE may be installed in a named environment rather than conda's base.
    condaEnvsRoot = '/usr/local/miniconda3/envs';
    if exist(condaEnvsRoot, 'dir') == 7
        envDirs = dir(condaEnvsRoot);
        envCount = 0;
        for ed = 1:numel(envDirs)
            if ~envDirs(ed).isdir || any(strcmp(envDirs(ed).name, {'.','..'}))
                continue;
            end
            candidates{end+1} = fullfile(condaEnvsRoot, envDirs(ed).name, 'bin', 'python'); %#ok<AGROW>
            envCount = envCount + 1;
            if envCount >= 20, break; end
        end
    end
end
candidates = unique([candidates, {'python3', 'python'}], 'stable');
probeFile = [tempname '.py'];
probeFid = fopen(probeFile, 'w');
if probeFid < 0, error('Could not create the Python MNE capability probe.'); end
probeCleanup = onCleanup(@() delete(probeFile)); %#ok<NASGU>
probeLines = {
    'from __future__ import print_function'
    'import sys, importlib'
    'print("MNE probe interpreter: " + sys.executable)'
    'sys.stdout.flush()'
    'import mne'
    'origin = str(getattr(mne, "__file__", None))'
    'paths = list(getattr(mne, "__path__", []))'
    'print("MNE module: " + origin + " | paths: " + repr(paths))'
    'sys.stdout.flush()'
    'io = importlib.import_module("mne.io")'
    'required = {"mne.io.read_raw_fif": getattr(io, "read_raw_fif", None), "mne.read_events": getattr(mne, "read_events", None), "mne.read_annotations": getattr(mne, "read_annotations", None), "mne.events_from_annotations": getattr(mne, "events_from_annotations", None)}'
    'missing = [name for name, function in required.items() if not callable(function)]'
    'if missing:'
    '    raise RuntimeError("Missing required MNE reader APIs: " + ", ".join(missing))'
    'version = str(getattr(mne, "__version__", "version unavailable"))'
    'print("SPIKESCOUT_MNE_OK|" + sys.executable + "|" + version + "|" + origin)'
    };
fprintf(probeFid, '%s\n', probeLines{:});
fclose(probeFid);
diagnostics = {};
for k = 1:numel(candidates)
    candidate = candidates{k};
    if any(candidate == '/') || any(candidate == char(92))
        if exist(candidate, 'file') ~= 2
            diagnostics{end+1} = sprintf('%s: executable not found', candidate); %#ok<AGROW>
            continue;
        end
    end
    cmd = sprintf('%s %s 2>&1', quote_system_arg(candidate), ...
        quote_system_arg(probeFile));
    [status, msg] = system(cmd);
    token = regexp(msg, 'SPIKESCOUT_MNE_OK\|([^\r\n|]+)\|([^\r\n|]+)\|([^\r\n]+)', 'tokens', 'once');
    if status == 0 && ~isempty(token)
        pythonExe = strtrim(token{1});
        fprintf('Python MNE verified: %s (MNE %s)\n', pythonExe, strtrim(token{2}));
        fprintf('MNE module source: %s\n', strtrim(token{3}));
        return;
    end
    msg = strtrim(msg);
    if numel(msg) > 1400, msg = msg(end-1399:end); end
    diagnostics{end+1} = sprintf('%s: %s', candidate, msg); %#ok<AGROW>
end
error('Step1:PythonMNEUnavailable', ...
    ['No usable Python with MNE was found. No FIF data were processed.\n', ...
    'MNE must provide the required FIF reader APIs; a missing version alone is allowed.\n', ...
    'Set opts.pythonExe to the full Python executable in your MNE environment,\n', ...
    'or set the SPIKESCOUT_PYTHON environment variable.\nTried:\n%s'], ...
    strjoin(diagnostics, sprintf('\n')));
end

function quoted = quote_system_arg(value)
% Quote one argument, not a command string; protects filenames with spaces.
value = char(value);
if any(value == char(0)) || any(value == char(10)) || any(value == char(13))
    error('Step1:InvalidSystemArgument', 'Newlines/NUL are not supported in a system argument.');
end
if ispc
    if any(value == '"')
        % Backslash escaping follows the Windows Python command-line parser.
        value = strrep(value, '"', [char(92) '"']);
    end
    quoted = ['"' value '"'];
else
    sq = char(39);
    quoted = [sq strrep(value, sq, [sq '"' sq '"' sq]) sq];
end
end

% function Tann = read_annotations_with_python_mne(rawFile, annotFile, opts)
% pyFile = [tempname '.py'];
% outCsv = [tempname '.csv'];
% fid = fopen(pyFile, 'w');
% if fid < 0, error('Could not create temp Python helper.'); end
% fprintf(fid, 'import sys, os\n');
% fprintf(fid, 'import mne\n');
% fprintf(fid, 'import pandas as pd\n');
% fprintf(fid, 'raw_file, accepted_file, out_csv = sys.argv[1], sys.argv[2], sys.argv[3]\n');
% %     fprintf(fid, 'raw = mne.io.read_raw_fif(raw_file, preload=False, verbose=False)\n');
% fprintf(fid, 'raw = mne.io.read_raw_fif(raw_file, preload=False)\n');
% fprintf(fid, 'base = os.path.basename(accepted_file).lower()\n');
% fprintf(fid, 'if "annot" in base:\n');
% fprintf(fid, '    ann = mne.read_annotations(accepted_file)\n');
% fprintf(fid, '    if len(ann) == 0:\n');
% fprintf(fid, '        pd.DataFrame({"raw_sample": [], "onset_sec": [], "code": [], "description": []}).to_csv(out_csv, index=False); sys.exit(0)\n');
% fprintf(fid, '    raw.set_annotations(ann)\n');
% fprintf(fid, '    events, event_id = mne.events_from_annotations(raw)\n');
% %     fprintf(fid, '    raw.set_annotations(ann, emit_warning=False)\n');
% %     fprintf(fid, '    events, event_id = mne.events_from_annotations(raw, verbose=False)\n');
% fprintf(fid, '    inv = {v:k for k,v in event_id.items()}\n');
% fprintf(fid, '    desc = [inv.get(int(c), "") for c in events[:,2]]\n');
% 
% fprintf(fid, 'else:\n');
% fprintf(fid, '    events = mne.read_events(accepted_file)\n');
% fprintf(fid, '    if events.size == 0:\n');
% 
% % fprintf(fid, 'else:\n');
% % fprintf(fid, '    raw = mne.io.read_raw_fif(raw_file, preload=False)\n');
% % fprintf(fid, '    if events.size == 0:\n');
% fprintf(fid, '        pd.DataFrame({"raw_sample": [], "onset_sec": [], "code": [], "description": []}).to_csv(out_csv, index=False); sys.exit(0)\n');
% fprintf(fid, '    desc = ["accepted_event"] * len(events)\n');
% fprintf(fid, 'onset_sec = (events[:,0] - raw.first_samp) / raw.info["sfreq"]\n');
% fprintf(fid, 'pd.DataFrame({"raw_sample": events[:,0].astype(int), "onset_sec": onset_sec, "code": events[:,2].astype(int), "description": desc}).to_csv(out_csv, index=False)\n');
% fclose(fid);
% cmd = sprintf('%s "%s" "%s" "%s" "%s"', opts.pythonExe, pyFile, rawFile, annotFile, outCsv);
% [status, msg] = system(cmd);
% if exist(pyFile,'file'), delete(pyFile); end
% if status ~= 0
%     if exist(outCsv,'file'), delete(outCsv); end
%     error('Python MNE accepted-event read failed:\n%s', msg);
% end
% Tann = readtable(outCsv, 'TextType','string');
% if exist(outCsv,'file'), delete(outCsv); end
% if ~isempty(opts.acceptedAnnotDescriptions) && height(Tann) > 0
%     keep = false(height(Tann),1);
%     for ii = 1:numel(opts.acceptedAnnotDescriptions)
%         keep = keep | contains(lower(Tann.description), lower(string(opts.acceptedAnnotDescriptions{ii})));
%     end
%     Tann = Tann(keep,:);
% end
% end

function [isSpike, matchedIdx, matchErr] = match_candidates(candCenter, acceptedCenter, tolSamp)
candCenter = round(candCenter(:));
acceptedCenter = round(acceptedCenter(:));
isSpike = false(numel(candCenter),1);
matchedIdx = nan(numel(candCenter),1);
matchErr = nan(numel(candCenter),1);
if isempty(candCenter) || isempty(acceptedCenter), return; end
for ii = 1:numel(candCenter)
    [err, jj] = min(abs(acceptedCenter - candCenter(ii)));
    if ~isempty(err) && err <= tolSamp
        isSpike(ii) = true;
        matchedIdx(ii) = jj;
        matchErr(ii) = acceptedCenter(jj) - candCenter(ii);
    end
end
end

function [E, kept] = extract_epochs(x, centers, nPre, nPost, useSingle)
centers = round(centers(:));
nChan = size(x,1);
nData = size(x,2);
nSamp = nPre + nPost + 1;
valid = centers > nPre & centers <= (nData - nPost);
centers = centers(valid);
if useSingle
    E = zeros(numel(centers), nSamp, nChan, 'single');
else
    E = zeros(numel(centers), nSamp, nChan);
end
for i = 1:numel(centers)
    idx = (centers(i)-nPre):(centers(i)+nPost);
    seg = x(:,idx)';
    if useSingle, E(i,:,:) = single(seg); else, E(i,:,:) = seg; end
end
kept = valid;
end

function noCenters = pick_random_background(nData, nNeed, spikeCenters, nPre, nPost, Fs, opts)
valid = true(nData,1);
valid(1:nPre) = false;
valid((nData-nPost+1):end) = false;
excludeSamp = round(opts.excludeAroundSpikeSec * Fs);
spikeCenters = round(spikeCenters(:));
spikeCenters = spikeCenters(spikeCenters >= 1 & spikeCenters <= nData);
for i = 1:numel(spikeCenters)
    lo = max(1, spikeCenters(i) - excludeSamp);
    hi = min(nData, spikeCenters(i) + excludeSamp);
    valid(lo:hi) = false;
end
candidates = find(valid);
if isempty(candidates), noCenters = []; return; end
candidates = candidates(randperm(numel(candidates)));
minSep = round(opts.minNoSpikeSeparationSec * Fs);
noCenters = [];
for i = 1:numel(candidates)
    c = candidates(i);
    if isempty(noCenters) || all(abs(c - noCenters) > minSep)
        noCenters(end+1,1) = c;
    end
    if numel(noCenters) >= nNeed, break; end
end
end

function metas = make_metas(Fs, tsec, opts, chanLabels, runBase, rater, rawFile, candidateEve, annotFile, metaFile, sampleRaw, sampleDs, code, label, kind, Tann)
metas = struct();
metas.Fs = Fs;
metas.tsec = tsec;
metas.winSec = opts.epochWinSec;
metas.chanLabels = chanLabels;
metas.base = runBase;
metas.rater = rater;
metas.rawFile = rawFile;
metas.candidateEveFile = candidateEve;
metas.annotFile = annotFile;
metas.metaFile = metaFile;
metas.sample = sampleRaw(:);
metas.sample_ds = sampleDs(:);
metas.code = code(:);
metas.label = label(:);
metas.kind = kind;
metas.acceptMatchToleranceSec = opts.acceptMatchToleranceSec;
metas.acceptedAnnotationTable = Tann;
metas.created = datestr(now);
end
