function outputs = Pipe_meta_Audit4(opts)
%PIPE_META_AUDIT4 Audit metadata coverage and explicit reviewer decisions.
%   outputs = Pipe_meta_Audit4;
%   opts.root = '/path/to/metadata/root'; % contains <Rater>/meta_files
%   outputs = Pipe_meta_Audit4(opts);
%
% For a manuscript cohort, use ONE of: cohortDatasetFile, subjectListFile,
% subjectIds. The MAT loader reads only subject-ID variables, never X arrays.
%   opts.cohortDatasetFile = '/path/to/reviewer_supervised_dataset.mat';
%   opts.expectedSubjectCount = 44;
%   opts.modelPlanFile = '/path/to/dataset_DL_ready_reviewer_supervised_plan.csv';
% Version 4.1 adds all-source and per-subject model-data inventories.
% Keep META_Audit4_Inventory.m alongside this function. Model plan labels
% are never substituted for individual reviewer decisions.
%
% Label contract: review_label must be an explicit 0/1 reviewer decision;
% valid_epoch must be 1. The legacy agree column is DIAGNOSTIC ONLY because
% older writers used it for epoch extractability. Missing labels are not 0.
% This audit cannot establish independent review or completion from metadata
% presence alone. Review the annotation sources before reporting reliability.
%
% Matching uses exact Base + raw sample, with no decision code in the key.
% Shared candidate identities and a common sample coordinate system are
% required. Independent event lists need a separate event-matching analysis.
% No Statistics and Machine Learning Toolbox is required.

if nargin < 1, opts = struct(); end
opts = fill_defaults(opts);
[cohortIds, cohortSource, filterCohort] = load_cohort(opts);
if ~isfolder(opts.root)
    error('Pipe_meta_Audit4:MissingRoot', 'Metadata root not found: %s', opts.root);
end

All = empty_rows();
FileAudit = empty_file_audit();
for rr = 1:numel(opts.raters)
    rater = opts.raters(rr);
    ff = dir(fullfile(opts.root, char(rater), 'meta_files', ...
        ['*_' char(rater) '_meta_data.txt']));
    for kk = 1:numel(ff)
        fn = fullfile(ff(kk).folder, ff(kk).name);
        suffix = ['_' char(rater) '_meta_data.txt'];
        base = string(ff(kk).name(1:end-numel(suffix)));
        subject = subject_from_base(base);
        inCohort = ~filterCohort || ismember(subject, cohortIds);
        try
            T = readtable(fn, 'FileType', 'text', 'VariableNamingRule', 'preserve');
            [rows, audit] = parse_metadata(T, fn, rater, base, subject, inCohort);
        catch ME
            rows = empty_rows();
            audit = file_audit_row(fn, rater, base, subject, inCohort);
            audit.Status = "read_or_parse_failed";
            audit.Detail = string(ME.message);
        end
        All = [All; rows]; %#ok<AGROW>
        FileAudit = [FileAudit; audit]; %#ok<AGROW>
    end
end

% Keep every source row for traceability. Conflicting duplicate decisions
% invalidate that candidate/rater rating; identical duplicates count once.
[All, DuplicateAudit] = handle_duplicates(All);
usable = All.InCohort & All.ExclusionReason == "";
Ratings = All(usable, :);
[Y, Candidates] = pivot_ratings(Ratings, opts.raters, opts.minRatersForConsensus);
Consensus = Candidates(Candidates.ConsensusStatus == "included", :);
[RunPairStats, PairGroup] = pair_summaries(Y, Candidates, opts);
RaterCoverage = coverage_summary(All, FileAudit, opts.raters);
CohortSubjects = cohort_summary(All, Ratings, cohortIds, filterCohort);
selectedFiles = FileAudit(FileAudit.InCohort, :);
selectedRows = All(All.InCohort, :);
Inventory = META_Audit4_Inventory(All, FileAudit, opts, cohortIds, filterCohort);

Summary = table(height(FileAudit), height(All), height(selectedFiles), ...
    height(selectedRows), numel(unique(selectedRows.Base)), ...
    numel(nonempty_unique(selectedRows.Subject)), height(Ratings), ...
    numel(nonempty_unique(Ratings.Subject)), height(Candidates), ...
    sum(Candidates.NReviewed >= 2), height(Consensus), ...
    sum(Candidates.ConsensusStatus == "tie"), ...
    sum(Consensus.Consensus == 1), sum(Consensus.Consensus == 0), ...
    sum(selectedRows.ExclusionReason == "duplicate_same_label"), ...
    sum(selectedRows.ExclusionReason == "conflicting_duplicate"), ...
    'VariableNames', {'FilesFound','MetadataRowsLoaded','FilesInScope', ...
    'MetadataRowsInScope','RunsInScope','SubjectsWithMetadata', ...
    'UsableUniqueRatings','SubjectsWithUsableRatings','CandidatesWithRatings', ...
    'CandidatesWithAtLeastTwoRatings','ConsensusCandidates','TiedCandidates', ...
    'ConsensusSpike','ConsensusReject','DuplicateRowsCollapsed', ...
    'ConflictingDuplicateRowsExcluded'});

% Each run receives a new directory so earlier outputs cannot be mistaken for
% current results and no previous audit is overwritten.
if ~isfolder(opts.outDir), mkdir(opts.outDir); end
outDir = fullfile(opts.outDir, ['audit_' datestr(now, 'yyyymmdd_HHMMSS_FFF')]);
baseOut = outDir;
nn = 1;
while isfolder(outDir)
    outDir = sprintf('%s_%02d', baseOut, nn);
    nn = nn + 1;
end
mkdir(outDir);
outputs = struct();
outputs.outDir = outDir;
outputs.fileAuditCsv = fullfile(outDir, 'META_FileAudit.csv');
outputs.coverageCsv = fullfile(outDir, 'META_RaterCoverage.csv');
outputs.subjectsCsv = fullfile(outDir, 'META_CohortSubjects.csv');
outputs.summaryCsv = fullfile(outDir, 'META_Summary.csv');
outputs.ratingsCsv = fullfile(outDir, 'META_UsableRatings.csv');
outputs.exclusionsCsv = fullfile(outDir, 'META_ExcludedRows.csv');
outputs.duplicatesCsv = fullfile(outDir, 'META_DuplicateAudit.csv');
outputs.runPairsCsv = fullfile(outDir, 'META_PairRunLevel.csv');
outputs.pairGroupCsv = fullfile(outDir, 'META_PairGroupLevel.csv');
outputs.candidatesCsv = fullfile(outDir, 'META_AllRatedCandidates.csv');
outputs.consensusCsv = fullfile(outDir, 'META_ConsensusCandidates.csv');
outputs.reportTxt = fullfile(outDir, 'META_Manuscript_Audit.txt');
outputs.matFile = fullfile(outDir, 'META_Audit4.mat');
outputs.initialSubjectsCsv = fullfile(outDir, 'META_InitialBySubject.csv');
outputs.initialSummaryCsv = fullfile(outDir, 'META_InitialSummary.csv');
writetable(Inventory.initialBySubject, outputs.initialSubjectsCsv);
writetable(Inventory.initialSummary, outputs.initialSummaryCsv);
if Inventory.hasPlan
    outputs.modelSubjectsCsv = fullfile(outDir, 'META_ModelBySubject.csv');
    outputs.modelSplitsCsv = fullfile(outDir, 'META_ModelBySplit.csv');
    outputs.modelPlanAuditCsv = fullfile(outDir, 'META_ModelPlanAudit.csv');
    writetable(Inventory.modelBySubject, outputs.modelSubjectsCsv);
    writetable(Inventory.modelBySplit, outputs.modelSplitsCsv);
    writetable(Inventory.planAudit, outputs.modelPlanAuditCsv);
end
writetable(FileAudit, outputs.fileAuditCsv);
writetable(RaterCoverage, outputs.coverageCsv);
writetable(CohortSubjects, outputs.subjectsCsv);
writetable(Summary, outputs.summaryCsv);
writetable(Ratings, outputs.ratingsCsv);
writetable(All(All.ExclusionReason ~= "", :), outputs.exclusionsCsv);
writetable(DuplicateAudit, outputs.duplicatesCsv);
writetable(RunPairStats, outputs.runPairsCsv);
writetable(PairGroup, outputs.pairGroupCsv);
writetable(Candidates, outputs.candidatesCsv);
writetable(Consensus, outputs.consensusCsv);
save(outputs.matFile, 'All','FileAudit','Ratings','Y','Candidates','Consensus', ...
    'DuplicateAudit','RunPairStats','PairGroup','RaterCoverage','CohortSubjects', ...
    'Summary','Inventory','opts','cohortIds','cohortSource','filterCohort');
write_report(outputs.reportTxt, opts, cohortSource, filterCohort, Summary, ...
    RaterCoverage, PairGroup, CohortSubjects, FileAudit);
META_Audit4_Inventory('report', outputs.reportTxt, Inventory);
outputs.summary = Summary;
outputs.raterCoverage = RaterCoverage;
outputs.pairGroup = PairGroup;
outputs.inventory = Inventory;

fprintf('\nMetadata audit complete.\n');
disp(Summary);
disp(RaterCoverage);
fprintf('\nInitial metadata inventory (candidate keys are not model epochs):\n');
disp(Inventory.initialSummary);
if Inventory.hasPlan
    fprintf('\nModel dataset: planned versus successfully extracted epochs\n');
    disp(Inventory.modelBySplit);
    disp(Inventory.planAudit);
end
if height(Ratings) == 0
    warning('Pipe_meta_Audit4:NoReviewerLabels', ...
        ['No usable explicit reviewer ratings. Coverage was saved, but ' ...
        'clinical agreement and consensus cannot be estimated from these inputs.']);
else
    disp(PairGroup);
end
if ~filterCohort
    fprintf('Scope: ALL metadata under root; not restricted to the manuscript cohort.\n');
elseif any(~CohortSubjects.HasUsableRatings)
    fprintf('Some requested cohort subjects have no usable reviewer ratings; see META_CohortSubjects.csv.\n');
end
if any(PairGroup.NOverlap > 0 & PairGroup.NDisagree == 0)
    fprintf('Perfect agreement detected: verify that source labels reflect independent reviewer decisions.\n');
end
fprintf('Report: %s\n', outputs.reportTxt);
end

function opts = fill_defaults(opts)
d.root = '/MEG_data/AHW_SpikeAnalysis/Processed/Spike-NoSpike_Mat_files';
d.outDir = ''; % defaults to root/META_Audit4_outputs
d.raters = ["Adi","Josh","Manoj","Pradeep"];
d.cohortDatasetFile = '';
d.subjectListFile = '';
d.subjectIds = strings(0,1);
d.expectedSubjectCount = [];
d.modelPlanFile = ''; % comma-delimited CSV, or MAT containing top-level Plan
d.minRatersForConsensus = 2;
d.bootstrapSamples = 2000; % subject-cluster bootstrap; 0 disables CIs
d.randomSeed = 20260910;
names = fieldnames(d);
unknown = setdiff(fieldnames(opts), names);
if ~isempty(unknown)
    error('Pipe_meta_Audit4:UnknownOption', 'Unknown option(s): %s', strjoin(unknown, ', '));
end
for ii = 1:numel(names)
    if ~isfield(opts, names{ii}), opts.(names{ii}) = d.(names{ii}); end
end
opts.raters = string(opts.raters(:));
assert(numel(opts.raters) >= 2 && numel(unique(opts.raters)) == numel(opts.raters), ...
    'Provide at least two distinct rater names.');
assert(all(~ismissing(opts.raters) & strlength(opts.raters) > 0), 'Empty rater name.');
if isempty(opts.outDir), opts.outDir = fullfile(opts.root, 'META_Audit4_outputs'); end
validateattributes(opts.bootstrapSamples, {'numeric'}, {'scalar','integer','nonnegative','finite'});
validateattributes(opts.randomSeed, {'numeric'}, {'scalar','integer','nonnegative','finite'});
validateattributes(opts.minRatersForConsensus, {'numeric'}, ...
    {'scalar','integer','>=',2,'<=',numel(opts.raters)});
end

function [ids, source, enabled] = load_cohort(opts)
hasMat = strlength(string(opts.cohortDatasetFile)) > 0;
hasList = strlength(string(opts.subjectListFile)) > 0;
hasIds = ~isempty(opts.subjectIds);
assert(double(hasMat) + double(hasList) + double(hasIds) <= 1, ...
    'Use only one cohort source: cohortDatasetFile, subjectListFile, or subjectIds.');
ids = strings(0,1);
source = "All metadata under root (no cohort restriction)";
enabled = hasMat || hasList || hasIds;
if hasMat
    fn = char(opts.cohortDatasetFile);
    info = whos('-file', fn);
    wanted = {'trainSubj','valSubj','testSubj', ...
        'subject_id_train','subject_id_val','subject_id_test'};
    selected = intersect(wanted, {info.name}, 'stable');
    assert(~isempty(selected), 'Cohort MAT contains no recognized top-level subject-ID variables.');
    S = load(fn, selected{:});
    for ii = 1:numel(selected)
        ids = [ids; string(S.(selected{ii})(:))]; %#ok<AGROW>
    end
    source = "Subject IDs from " + string(fn);
elseif hasList
    fn = char(opts.subjectListFile);
    [~,~,ext] = fileparts(fn);
    if strcmpi(ext, '.txt')
        ids = strtrim(splitlines(string(fileread(fn))));
        if ~isempty(ids) && ismember(lower(ids(1)), ["subject","subjectid","subject_id"])
            ids(1) = [];
        end
    else
        T = readtable(fn, 'VariableNamingRule', 'preserve', 'TextType', 'string');
        ix = column_index(T, {'subject','subjectid'});
        assert(~isempty(ix), 'Subject-list table requires a Subject or SubjectID column.');
        ids = string(T{:,ix});
    end
    source = "Subject IDs from " + string(fn);
elseif hasIds
    ids = string(opts.subjectIds(:));
    source = "Explicit opts.subjectIds";
end
ids = nonempty_unique(lower(strtrim(ids)));
if enabled, assert(~isempty(ids), 'The requested cohort list is empty.'); end
if ~isempty(opts.expectedSubjectCount)
    validateattributes(opts.expectedSubjectCount, {'numeric'}, {'scalar','integer','positive'});
    assert(enabled, 'expectedSubjectCount requires an explicit cohort source.');
    assert(numel(ids) == opts.expectedSubjectCount, ...
        'Cohort source has %d unique subjects; expected %d.', numel(ids), opts.expectedSubjectCount);
end
end

function T = empty_rows()
names = {'Rater','Base','Subject','Sample','EventCode','LegacyAgree', ...
    'ReviewLabel','ValidEpoch','LabelSource','SourceFile','SourceRow', ...
    'InCohort','ExclusionReason'};
types = {'string','string','string','double','double','double','double', ...
    'double','string','string','double','logical','string'};
T = table('Size',[0 numel(names)],'VariableTypes',types,'VariableNames',names);
end

function T = empty_file_audit()
T = file_audit_row('','','','',false);
T(1,:) = [];
end

function T = file_audit_row(fn, rater, base, subject, inCohort)
T = table(string(fn),string(rater),string(base),string(subject),logical(inCohort), ...
    "", "", 0, "", "", "", false, false, "unavailable", 0,0,0,0,0,0, ...
    'VariableNames', {'SourceFile','Rater','Base','Subject','InCohort', ...
    'Status','Detail','NRows','SampleColumn','ReviewLabelColumn','ValidEpochColumn', ...
    'HasReviewLabel','HasValidEpoch','AgreeVsValidEpoch','NSampleZero', ...
    'NInvalidSample','NValidEpoch','NBinaryReviewLabels','NEligibleBeforeDuplicates', ...
    'NMissingOrInvalidReviewLabels'});
end

function [rows, audit] = parse_metadata(T, fn, rater, base, subject, inCohort)
n = height(T);
audit = file_audit_row(fn, rater, base, subject, inCohort);
audit.NRows = n;
rows = empty_rows();
if n == 0, audit.Status = "empty_meta"; return; end
sampleIx = column_index(T, {'sample','sampleraw','rawsample','eventsample'});
labelIx = column_index(T, {'reviewlabel'});
validIx = column_index(T, {'validepoch'});
agreeIx = column_index(T, {'agree'});
codeIx = column_index(T, {'code','eventcode'});
sourceIx = column_index(T, {'labelsource'});
audit.HasReviewLabel = ~isempty(labelIx);
audit.HasValidEpoch = ~isempty(validIx);
audit.SampleColumn = column_name(T, sampleIx);
audit.ReviewLabelColumn = column_name(T, labelIx);
audit.ValidEpochColumn = column_name(T, validIx);
sample = numeric_column(T, sampleIx, false);
label = numeric_column(T, labelIx, true);
valid = numeric_column(T, validIx, true);
legacy = numeric_column(T, agreeIx, true);
code = numeric_column(T, codeIx, false);
labelSource = repmat("", n,1);
if ~isempty(sourceIx), labelSource = lower(strtrim(string(T{:,sourceIx}))); end
labelSource(ismissing(labelSource)) = "";
sampleOk = isfinite(sample) & sample > 0 & sample == fix(sample) & sample <= flintmax;
labelOk = ismember(label, [0 1]);
validOk = valid == 1;
audit.NSampleZero = sum(sample == 0);
audit.NInvalidSample = sum(~sampleOk);
audit.NValidEpoch = sum(validOk);
audit.NBinaryReviewLabels = sum(labelOk);
audit.NMissingOrInvalidReviewLabels = sum(~labelOk);
if ~isempty(agreeIx) && ~isempty(validIx)
    joint = isfinite(legacy) & isfinite(valid);
    if any(joint)
        if all(legacy(joint) == valid(joint))
            audit.AgreeVsValidEpoch = "identical_on_finite_rows";
        else
            audit.AgreeVsValidEpoch = "different";
        end
    else
        audit.AgreeVsValidEpoch = "no_joint_finite_rows";
    end
end
reason = repmat("", n,1);
if isempty(labelIx), reason(:) = "missing_explicit_review_label";
elseif isempty(validIx), reason(:) = "missing_valid_epoch_flag";
else
    reason(~labelOk) = "missing_or_nonbinary_review_label";
    reason(~validOk) = "invalid_or_unknown_epoch";
end
% If provenance explicitly says unreviewed/invalid, do not count its label.
unreviewed = ismember(labelSource, ["invalid_epoch","unreviewed", ...
    "not_reviewed","unknown","missing_annotation"]);
reason(unreviewed) = "unreviewed_or_invalid_label_source";
reason(~sampleOk) = "invalid_or_seed_sample";
audit.NEligibleBeforeDuplicates = sum(reason == "");
if ~inCohort, reason(:) = "outside_requested_cohort"; end
rows = table(repmat(rater,n,1), repmat(base,n,1), repmat(subject,n,1), ...
    sample,code,legacy,label,valid,labelSource,repmat(string(fn),n,1), ...
    (1:n)',repmat(logical(inCohort),n,1),reason, ...
    'VariableNames', rows.Properties.VariableNames);
if isempty(sampleIx)
    audit.Status = "unsupported_sample_schema";
elseif isempty(labelIx)
    audit.Status = "metadata_only_no_review_label";
elseif isempty(validIx)
    audit.Status = "missing_valid_epoch_flag";
elseif audit.NEligibleBeforeDuplicates == 0
    audit.Status = "no_usable_ratings";
else
    audit.Status = "explicit_ratings_available";
end
audit.Detail = "Availability does not establish independent or completed review.";
end

function ix = column_index(T, keys)
names = lower(regexprep(string(T.Properties.VariableNames), '[^a-zA-Z0-9]', ''));
ix = [];
for ii = 1:numel(keys)
    hits = find(names == string(keys{ii}));
    assert(numel(hits) <= 1, 'Ambiguous metadata columns for %s.', keys{ii});
    if ~isempty(hits), ix = hits; return; end
end
end

function name = column_name(T, ix)
name = "";
if ~isempty(ix), name = string(T.Properties.VariableNames{ix}); end
end

function x = numeric_column(T, ix, binaryText)
x = nan(height(T),1);
if isempty(ix), return; end
v = T{:,ix};
if isnumeric(v) || islogical(v), x = double(v(:)); return; end
s = lower(strtrim(string(v)));
x = str2double(s(:));
if binaryText
    x(ismember(s, ["true","yes","spike","accepted","accepted_spike"])) = 1;
    x(ismember(s, ["false","no","nospike","no-spike","reject", ...
        "rejected","rejected_candidate_nospike"])) = 0;
end
end

function sid = subject_from_base(base)
tok = regexpi(char(base), '^(.*?)_Run\d+', 'tokens', 'once');
sid = "";
if ~isempty(tok), sid = lower(strtrim(string(tok{1}))); end
end

function ids = nonempty_unique(ids)
ids = string(ids(:));
ids = unique(ids(~ismissing(ids) & strlength(strtrim(ids)) > 0), 'stable');
end

function [All, D] = handle_duplicates(All)
D = table('Size',[0 7], 'VariableTypes', ...
    {'string','string','string','double','double','double','string'}, ...
    'VariableNames', {'Rater','Base','Subject','Sample','NSourceRows','NDistinctLabels','Status'});
ix = find(All.InCohort & All.ExclusionReason == "");
if isempty(ix), return; end
G = findgroups(All.Rater(ix), All.Base(ix), All.Sample(ix));
for gg = 1:max(G)
    jj = ix(G == gg);
    if numel(jj) <= 1, continue; end
    nd = numel(unique(All.ReviewLabel(jj)));
    if nd == 1
        All.ExclusionReason(jj(2:end)) = "duplicate_same_label";
        status = "identical_duplicates_collapsed";
    else
        All.ExclusionReason(jj) = "conflicting_duplicate";
        status = "conflicting_rating_excluded";
    end
    j = jj(1);
    D = [D; table(All.Rater(j),All.Base(j),All.Subject(j),All.Sample(j), ...
        numel(jj),nd,status,'VariableNames',D.Properties.VariableNames)]; %#ok<AGROW>
end
end

function [Y, C] = pivot_ratings(R, raters, minRaters)
names = {'Base','Subject','Sample','NReviewed','NSpike','NReject','Consensus','ConsensusStatus'};
types = {'string','string','double','double','double','double','double','string'};
C = table('Size',[0 numel(names)],'VariableTypes',types,'VariableNames',names);
Y = nan(0,numel(raters));
if ~isempty(R)
    [G, bases, samples] = findgroups(R.Base, R.Sample);
    Y = nan(numel(bases),numel(raters));
    subject = strings(numel(bases),1);
    for gg = 1:numel(bases)
        ix = find(G == gg);
        subject(gg) = R.Subject(ix(1));
        for ii = 1:numel(ix)
            rr = find(raters == R.Rater(ix(ii)),1);
            Y(gg,rr) = R.ReviewLabel(ix(ii));
        end
    end
    nReviewed = sum(isfinite(Y),2);
    nSpike = sum(Y == 1,2);
    nReject = sum(Y == 0,2);
    con = nan(size(nReviewed));
    status = repmat("insufficient_raters",size(nReviewed));
    enough = nReviewed >= minRaters;
    status(enough & nSpike == nReject) = "tie";
    keep = enough & nSpike ~= nReject;
    status(keep) = "included";
    con(keep) = double(nSpike(keep) > nReject(keep));
    C = table(bases,subject,samples,nReviewed,nSpike,nReject,con,status,'VariableNames',names);
end
for rr = 1:numel(raters)
    varName = matlab.lang.makeValidName(['Label_' char(raters(rr))]);
    assert(~ismember(varName,C.Properties.VariableNames), 'Rater names yield duplicate label columns.');
    C.(varName) = Y(:,rr);
end
end

function [Runs, Pairs] = pair_summaries(Y, C, opts)
names = {'Pair','RaterA','RaterB','Base','Subject','NOverlap','NAgree','NDisagree', ...
    'NBothReject','NARejectBSpike','NASpikeBReject','NBothSpike','AgreeRate','Kappa'};
types = [repmat({'string'},1,5) repmat({'double'},1,9)];
Runs = table('Size',[0 numel(names)],'VariableTypes',types,'VariableNames',names);
pn = {'Pair','RaterA','RaterB','NRunsWithOverlap','NSubjectsWithOverlap', ...
    'NOverlap','NAgree','NDisagree','NBothReject','NARejectBSpike','NASpikeBReject', ...
    'NBothSpike','MicroAgreeRate','PooledKappa','MacroRunAgreeRate', ...
    'MacroRunKappa','WeightedRunKappa','NRunsWithDefinedKappa', ...
    'AgreeCI95Low','AgreeCI95High','KappaCI95Low','KappaCI95High', ...
    'BootstrapSamples','BootstrapValidKappa','CIStatus'};
pt = [repmat({'string'},1,3) repmat({'double'},1,21) {'string'}];
Pairs = table('Size',[0 numel(pn)],'VariableTypes',pt,'VariableNames',pn);
stream = RandStream('mt19937ar','Seed',opts.randomSeed);
bases = unique(C.Base);
for aa = 1:numel(opts.raters)
    for bb = aa+1:numel(opts.raters)
        pair = opts.raters(aa) + "_vs_" + opts.raters(bb);
        start = height(Runs) + 1;
        for kk = 1:numel(bases)
            ix = C.Base == bases(kk) & isfinite(Y(:,aa)) & isfinite(Y(:,bb));
            if ~any(ix), continue; end
            ct = confusion_counts(Y(ix,aa),Y(ix,bb));
            [ar,kap] = agreement_from_counts(ct);
            first = find(ix,1);
            Runs = [Runs; table(pair,opts.raters(aa),opts.raters(bb), ...
                bases(kk),C.Subject(first),sum(ct),ct(1)+ct(4),ct(2)+ct(3), ...
                ct(1),ct(2),ct(3),ct(4),ar,kap,'VariableNames',names)]; %#ok<AGROW>
        end
        R = Runs(start:end,:);
        ct = [sum(R.NBothReject),sum(R.NARejectBSpike), ...
            sum(R.NASpikeBReject),sum(R.NBothSpike)];
        [ar,kap] = agreement_from_counts(ct);
        knownSubjects = nonempty_unique(R.Subject);
        kvalid = isfinite(R.Kappa);
        wkap = NaN;
        if any(kvalid)
            wkap = sum(R.NOverlap(kvalid).*R.Kappa(kvalid))/sum(R.NOverlap(kvalid));
        end
        [aci,kci,nvalid,ciStatus] = bootstrap_pair(R,opts.bootstrapSamples,stream);
        Pairs = [Pairs; table(pair,opts.raters(aa),opts.raters(bb),height(R), ...
            numel(knownSubjects),sum(ct),ct(1)+ct(4),ct(2)+ct(3), ...
            ct(1),ct(2),ct(3),ct(4),ar,kap,mean(R.AgreeRate,'omitnan'), ...
            mean(R.Kappa,'omitnan'),wkap,sum(kvalid),aci(1),aci(2),kci(1),kci(2), ...
            opts.bootstrapSamples,nvalid,ciStatus,'VariableNames',pn)]; %#ok<AGROW>
    end
end
end

function ct = confusion_counts(a,b)
ct = [sum(a==0 & b==0),sum(a==0 & b==1),sum(a==1 & b==0),sum(a==1 & b==1)];
end

function [ar,k] = agreement_from_counts(ct)
n = sum(ct);
ar = NaN; k = NaN;
if n == 0, return; end
ar = (ct(1)+ct(4))/n;
pa = (ct(3)+ct(4))/n;
pb = (ct(2)+ct(4))/n;
pe = pa*pb + (1-pa)*(1-pb);
% Identical constant labels have agreement=1 but undefined Cohen's kappa.
if 1-pe > eps, k = (ar-pe)/(1-pe); end
end

function [aci,kci,nvalid,status] = bootstrap_pair(R,B,stream)
aci = [NaN NaN]; kci = [NaN NaN]; nvalid = 0;
status = "disabled";
if B == 0, return; end
if isempty(R), status = "no_overlap"; return; end
if any(strlength(R.Subject)==0), status = "unknown_subject_ids"; return; end
subjects = unique(R.Subject);
if numel(subjects) < 2, status = "fewer_than_two_subjects"; return; end
counts = zeros(numel(subjects),4);
for ii = 1:numel(subjects)
    ix = R.Subject == subjects(ii);
    counts(ii,:) = [sum(R.NBothReject(ix)),sum(R.NARejectBSpike(ix)), ...
        sum(R.NASpikeBReject(ix)),sum(R.NBothSpike(ix))];
end
A = nan(B,1); K = nan(B,1);
for ii = 1:B
    draw = randi(stream,numel(subjects),numel(subjects),1);
    [A(ii),K(ii)] = agreement_from_counts(sum(counts(draw,:),1));
end
aci = percentile_interval(A);
nvalid = sum(isfinite(K));
status = "subject_cluster_percentile";
% Do not report a kappa CI when most bootstrap samples are degenerate.
if nvalid >= max(2,ceil(0.5*B))
    kci = percentile_interval(K);
else
    status = "agreement_CI_only_degenerate_kappa";
end
end

function ci = percentile_interval(x)
x = sort(x(isfinite(x)));
ci = [NaN NaN];
if numel(x) < 2, return; end
for ii = 1:2
    p = [0.025 0.975];
    pos = 1 + (numel(x)-1)*p(ii);
    lo = floor(pos); hi = ceil(pos);
    ci(ii) = x(lo) + (pos-lo)*(x(hi)-x(lo));
end
end

function T = coverage_summary(All,F,raters)
names = {'Rater','FilesFound','RunsWithMetadata','SubjectsWithMetadata', ...
    'MetadataRows','UsableUniqueRatings','RunsWithUsableRatings', ...
    'SubjectsWithUsableRatings','FilesMissingReviewLabel','FilesReadFailed', ...
    'ExcludedRows','DuplicateRowsCollapsed','ConflictingDuplicateRows'};
T = table('Size',[0 numel(names)],'VariableTypes',[{'string'} repmat({'double'},1,12)], ...
    'VariableNames',names);
for rr = 1:numel(raters)
    R = All(All.Rater==raters(rr) & All.InCohort,:);
    M = F(F.Rater==raters(rr) & F.InCohort,:);
    U = R(R.ExclusionReason=="",:);
    T = [T; table(raters(rr),height(M),numel(unique(M.Base)), ...
        numel(nonempty_unique(M.Subject)),height(R),height(U),numel(unique(U.Base)), ...
        numel(nonempty_unique(U.Subject)),sum(M.Status=="metadata_only_no_review_label"), ...
        sum(M.Status=="read_or_parse_failed"),sum(R.ExclusionReason~=""), ...
        sum(R.ExclusionReason=="duplicate_same_label"), ...
        sum(R.ExclusionReason=="conflicting_duplicate"),'VariableNames',names)]; %#ok<AGROW>
end
end

function T = cohort_summary(All,Ratings,ids,enabled)
if ~enabled, ids = nonempty_unique(All.Subject); end
T = table(ids,false(numel(ids),1),false(numel(ids),1),zeros(numel(ids),1), ...
    zeros(numel(ids),1),'VariableNames', ...
    {'Subject','HasMetadata','HasUsableRatings','RunsWithMetadata','UsableUniqueRatings'});
for ii = 1:numel(ids)
    ix = All.Subject==ids(ii) & All.InCohort;
    ir = Ratings.Subject==ids(ii);
    T.HasMetadata(ii) = any(ix);
    T.HasUsableRatings(ii) = any(ir);
    T.RunsWithMetadata(ii) = numel(unique(All.Base(ix)));
    T.UsableUniqueRatings(ii) = sum(ir);
end
end

function write_report(fn,opts,source,filtered,S,C,P,Subjects,F)
fid = fopen(fn,'w');
assert(fid > 0,'Cannot write audit report: %s',fn);
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'SpikeScout metadata and reviewer-label audit (version 4.1)\n\n');
fprintf(fid,'Input root: %s\nCohort source: %s\n',opts.root,char(source));
fprintf(fid,['Labels: explicit review_label in {0,1}, valid_epoch=1, positive integer sample.\n' ...
    'Legacy agree is diagnostic only. Candidate matching: exact Base + sample.\n' ...
    'Missing ratings are not rejections. Conflicting duplicate ratings are excluded.\n\n']);
fprintf(fid,'Metadata files found: %d; source rows loaded: %d.\n',S.FilesFound,S.MetadataRowsLoaded);
fprintf(fid,'In scope: %d metadata rows; %d runs; %d identifiable subjects.\n', ...
    S.MetadataRowsInScope,S.RunsInScope,S.SubjectsWithMetadata);
fprintf(fid,'Usable unique reviewer/candidate ratings: %d, from %d subjects.\n', ...
    S.UsableUniqueRatings,S.SubjectsWithUsableRatings);
fprintf(fid,'Candidate keys with usable ratings: %d; with at least two: %d.\n', ...
    S.CandidatesWithRatings,S.CandidatesWithAtLeastTwoRatings);
fprintf(fid,'Consensus candidates: %d (spike=%d, reject=%d); ties=%d.\n', ...
    S.ConsensusCandidates,S.ConsensusSpike,S.ConsensusReject,S.TiedCandidates);
fprintf(fid,'Minimum raters for consensus: %d; strict majority, ties unresolved.\n',opts.minRatersForConsensus);
fprintf(fid,'Duplicate rows collapsed: %d; conflicting duplicate rows excluded: %d.\n\n', ...
    S.DuplicateRowsCollapsed,S.ConflictingDuplicateRowsExcluded);
fprintf(fid,'Reviewer coverage (availability does not prove completed review):\n');
for ii = 1:height(C)
    fprintf(fid,'%s: files=%d, metadata runs=%d, metadata rows=%d, usable ratings=%d, usable subjects=%d.\n', ...
        char(C.Rater(ii)),C.FilesFound(ii),C.RunsWithMetadata(ii),C.MetadataRows(ii), ...
        C.UsableUniqueRatings(ii),C.SubjectsWithUsableRatings(ii));
end
fprintf(fid,'\nPairwise agreement on jointly rated candidates:\n');
for ii = 1:height(P)
    fprintf(fid,['%s: paired candidates=%d, runs=%d, subjects=%d, agreement=%.6g ' ...
        '[%.6g, %.6g], pooled kappa=%.6g [%.6g, %.6g], CI status=%s.\n'], ...
        char(P.Pair(ii)),P.NOverlap(ii),P.NRunsWithOverlap(ii),P.NSubjectsWithOverlap(ii), ...
        P.MicroAgreeRate(ii),P.AgreeCI95Low(ii),P.AgreeCI95High(ii), ...
        P.PooledKappa(ii),P.KappaCI95Low(ii),P.KappaCI95High(ii),char(P.CIStatus(ii)));
end
fprintf(fid,['\nInterpretation and manuscript checks:\n' ...
    '- This is a metadata audit, not a meta-analysis of studies.\n' ...
    '- Files and rows in reviewer folders do not establish independent clinical decisions.\n' ...
    '- Check original annotation sources and review completion before interpreting labels.\n' ...
    '- Consensus means agreement among available labels, not an independent gold standard.\n' ...
    '- Candidate rejection differs from randomly sampled background used in model training.\n' ...
    '- Audit row/candidate counts are not the model-ready epoch count; link to the epoch plan.\n' ...
    '- Run averages of kappa differ from kappa computed from pooled counts.\n' ...
    '- Undefined kappa remains NaN; it is never replaced with zero or one.\n' ...
    '- CIs resample subjects with all their paired ratings (%d resamples). Small subject counts ' ...
    'and class-degenerate samples limit their interpretation; inspect CIStatus and BootstrapValidKappa.\n'], ...
    opts.bootstrapSamples);
if ~filtered
    fprintf(fid,'ACTION: No manuscript cohort filter was supplied. Do not describe this as the 44-subject audit.\n');
else
    fprintf(fid,'Requested cohort subjects: %d; without usable ratings: %d.\n', ...
        height(Subjects),sum(~Subjects.HasUsableRatings));
    fprintf(fid,'Subject filtering includes all matching runs; confirm run/candidate inclusion against the dataset plan.\n');
end
if S.UsableUniqueRatings == 0
    fprintf(fid,'ACTION: No explicit valid reviewer labels; report coverage only, not clinical kappa or consensus.\n');
end
if any(P.NOverlap > 0 & P.NDisagree == 0)
    fprintf(fid,'ACTION: At least one pair has perfect agreement. Verify independent label provenance.\n');
end
if any(F.InCohort & F.Status=="read_or_parse_failed")
    fprintf(fid,'ACTION: Some metadata files could not be read; inspect META_FileAudit.csv.\n');
end
fprintf(fid,'No reviewer quality ranking is generated. Output tables may contain identifying filenames/subject IDs.\n');
end
