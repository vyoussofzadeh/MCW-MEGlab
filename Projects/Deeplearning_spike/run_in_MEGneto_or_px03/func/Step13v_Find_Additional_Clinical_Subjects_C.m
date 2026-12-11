function R = Step13v_Find_Additional_Clinical_Subjects_C(datasetFile,auditFiles,in)
% Inventory additional subjects from one or more Step0 clinical audits.
% Optional in.archiveRoot adds dated study folders for further archive audit.
% Optional in.reservedSubjects excludes independent test subjects by ID.
% Optional in.subjectAliases is a verified table with Alias and SubjectID columns.
% R.ArchiveIdentityReview lists names held out for identity or do-not-use review.
% R.CandidateRuns lists available records that still need review.
% R.ArchiveStudies lists dated archive leads for subjects without a usable audit.
% R.AuditRuns.StudyDate is inferred from the FIF path where available.
% This inventory reads metadata only and writes no labels or datasets.

if nargin < 2, auditFiles = strings(0,1); end
if nargin < 3 || isempty(in), in = struct(); end
opts = struct('archiveRoot','','reservedSubjects',strings(0,1),'targetSubjects',200, ...
    'subjectAliases',table());
assert(isstruct(in) && isscalar(in),'Supply optional settings as one struct.');
for field = fieldnames(in).'
    name = field{1};
    assert(isfield(opts,name),'Unknown cohort inventory option %s.',name);
    opts.(name) = in.(name);
end
validateattributes(opts.targetSubjects,{'numeric'},{'scalar','integer','positive','finite'});
assert(isfile(datasetFile),'Supply the completed baseline Manoj + Clinical MAT.');
fields = {'subject_id_train','subject_id_val','subject_id_test','buildInfo'};
D = load(datasetFile,fields{:});
assert(all(isfield(D,fields)) && D.buildInfo.complete && ...
    isfield(D.buildInfo,'clinicalAddition'),'Expected the completed combined dataset with subject IDs.');
currentKeys = [subject_key(D.subject_id_train); subject_key(D.subject_id_val); ...
    subject_key(D.subject_id_test)];
assert(~isempty(currentKeys) && all(valid_id(currentKeys)),'Baseline contains missing subject IDs.');
aliases = prepare_aliases(opts.subjectAliases);
reservedKeys = subject_key(opts.reservedSubjects);
assert(all(valid_id(reservedKeys)),'Reserved subject IDs must be nonempty.');
existing = unique(resolve_alias(currentKeys,aliases));
oldCount = numel(unique(currentKeys));
if numel(existing)<oldCount
    fprintf('Verified aliases collapsed %d baseline IDs into %d subjects.\n',oldCount,numel(existing));
end
reserved = unique(resolve_alias(reservedKeys,aliases));
[~,protectedBases] = needs_identity_review([currentKeys;reservedKeys],aliases);
protectedBases = unique(protectedBases);

[AuditedSubjects,AuditRuns,sourceFiles] = inventory_audits( ...
    auditFiles,existing,reserved,aliases,protectedBases);
archiveRequested = strlength(string(opts.archiveRoot)) > 0;
archiveScanned = archiveRequested && isfolder(opts.archiveRoot);
ArchiveSubjects = table();
ArchiveStudies = table();
ArchiveIdentityReview = table();
if archiveScanned
    [ArchiveSubjects,ArchiveStudies,ArchiveIdentityReview] = inventory_archive( ...
        opts.archiveRoot,existing,reserved,AuditedSubjects,aliases,protectedBases);
elseif archiveRequested
    warning('ClinicalCohort:Archive','The archive is unavailable on this host: %s',char(opts.archiveRoot));
end
ready = AuditRuns.RawAccessible & ~AuditRuns.ProvenanceConflict & ~AuditRuns.IdentityReview & ...
    ~AuditRuns.AlreadyInCohort & ~AuditRuns.Reserved;
ReadyRuns = AuditRuns(ready,:);
readySubjects = AuditedSubjects(AuditedSubjects.Status=="available_for_review",:);
additionalNeeded = max(0,opts.targetSubjects-numel(existing));
remainingIfApproved = max(0,additionalNeeded-height(readySubjects));
otherArchive = NaN;
if archiveScanned
    otherArchive = nnz(ArchiveSubjects.NeedsArchiveAudit);
end
Summary = table(numel(existing),opts.targetSubjects,additionalNeeded,height(AuditedSubjects), ...
    nnz(AuditedSubjects.AlreadyInCohort),nnz(AuditedSubjects.Reserved & ~AuditedSubjects.AlreadyInCohort), ...
    height(readySubjects),height(ReadyRuns),nnz(ReadyRuns.NeedsVariantChoice), ...
    numel(unique(AuditRuns.RawFile(AuditRuns.ProvenanceConflict))),remainingIfApproved,otherArchive, ...
    'VariableNames',{'BaselineSubjects','TargetSubjects','AdditionalSubjectsNeeded','AuditedSubjects', ...
    'AuditedBaselineOverlap','AuditedReserved','NewAuditedSubjectsWithFIF','NewAuditedFIFs', ...
    'NewFIFsWithVariantChoice','AuditFIFsWithConflictingProvenance', ...
    'RemainingIfAllNewAuditSubjectsQualify','ArchiveSubjectsToAudit'});
R = struct('Summary',Summary,'CandidateSubjects',readySubjects,'CandidateRuns',ReadyRuns, ...
    'AuditRuns',AuditRuns,'AuditedSubjects',AuditedSubjects,'ArchiveSubjects',ArchiveSubjects, ...
    'ArchiveStudies',ArchiveStudies,'ArchiveIdentityReview',ArchiveIdentityReview, ...
    'ArchiveScanned',archiveScanned,'AuditFiles',sourceFiles);
disp(Summary)
fprintf('Candidate subjects still need annotation, timing and waveform review before training.\n');
end

function [subjects,runs,files] = inventory_audits(auditFiles,existing,reserved,aliases,protectedBases)
files = string(auditFiles);
files = clean_text(files);
files = unique(files(strlength(files)>0),'stable');
cols = {'SubjectId','SubjectKey','RawFile','RunKey','ProcessingVariant','AuditFile','AuditRow'};
types = {'string','string','string','string','string','string','double'};
runs = table('Size',[0,numel(cols)],'VariableTypes',types,'VariableNames',cols);
ids = strings(0,1);
keys = strings(0,1);
for k = 1:numel(files)
    assert(isfile(files(k)),'Clinical audit is unavailable: %s',char(files(k)));
    expected = {'SubjectId','RawFile','RawFound','RunKey','ProcessingVariant'};
    input = detectImportOptions(files(k),'TextType','string');
    assert(all(ismember(expected,input.VariableNames)), ...
        'Use a Step0 clinical audit with these fields: %s',strjoin(expected,', '));
    input = setvartype(input,expected,'string');
    input.SelectedVariableNames = expected;
    A = readtable(files(k),input);
    id = clean_text(A.SubjectId);
    original = subject_key(id);
    key = resolve_alias(original,aliases);
    allowed = ~startsWith(original,"donotuse");
    ids = [ids;id(valid_id(key) & allowed)]; %#ok<AGROW>
    keys = [keys;key(valid_id(key) & allowed)]; %#ok<AGROW>
    raw = clean_text(A.RawFile);
    normalizedPath = lower(replace(raw,"\","/"));
    suppressed = ~cellfun(@isempty,regexp(cellstr(normalizedPath), ...
        '(?:^|/)epilepsy/do[ _.-]*not[ _.-]*use','once'));
    run = clean_text(A.RunKey);
    variant = clean_text(A.ProcessingVariant);
    found = ismember(lower(clean_text(A.RawFound)),["true","1","yes"]);
    keep = find(found & allowed & ~suppressed & valid_id(key) & valid_id(raw) & valid_id(run));
    T = table(id(keep),key(keep),raw(keep),run(keep),variant(keep), ...
        repmat(files(k),numel(keep),1),keep,'VariableNames',cols);
    runs = [runs;T]; %#ok<AGROW>
end
if ~isempty(runs)
    claims = table(runs.RawFile,runs.SubjectKey,lower(runs.RunKey), ...
        'VariableNames',{'RawFile','SubjectKey','RunKey'});
    [~,index] = unique(claims,'stable');
    runs = runs(index,:);
end

tokens = regexp(cellstr(replace(runs.RawFile,"\","/")), ...
    '(?i)(?:^|/)epilepsy/[^/]+/([0-9]{8}|[0-9]{6})(?=/|$)','tokens','once');
studyNames = strings(height(runs),1);
for k = find(~cellfun(@isempty,tokens(:))).'
    studyNames(k) = string(tokens{k}{1});
end
runs.StudyDate = parse_study_dates(studyNames);
original = subject_key(runs.SubjectId);
runs.IdentityReview = needs_identity_review(original,aliases) | ismember(runs.SubjectKey,protectedBases);
runs.AlreadyInCohort = ismember(runs.SubjectKey,existing);
runs.Reserved = ismember(runs.SubjectKey,reserved);
runs.RawAccessible = false(height(runs),1);
runs.ProvenanceConflict = false(height(runs),1);
runs.NeedsVariantChoice = false(height(runs),1);
if ~isempty(runs)
    runs.RawAccessible = isfile(runs.RawFile);
    rawGroup = findgroups(runs.RawFile);
    claimCount = accumarray(rawGroup,1);
    runs.ProvenanceConflict = claimCount(rawGroup)>1;
    group = findgroups(runs.SubjectKey,studyNames,lower(runs.RunKey));
    usable = runs.RawAccessible & ~runs.ProvenanceConflict & ~runs.IdentityReview;
    variantCount = accumarray(group,double(usable),[max(group),1]);
    runs.NeedsVariantChoice = usable & variantCount(group)>1;
end

[SubjectKey,first] = unique(keys);
SubjectId = ids(first);
AlreadyInCohort = ismember(SubjectKey,existing);
Reserved = ismember(SubjectKey,reserved);
ScannedFIFs = zeros(numel(SubjectKey),1);
AccessibleFIFs = zeros(numel(SubjectKey),1);
AccessibleRuns = zeros(numel(SubjectKey),1);
IdentityReview = false(numel(SubjectKey),1);
if ~isempty(runs)
    [~,subjectRows] = ismember(runs.SubjectKey,SubjectKey);
    scanned = unique(table(subjectRows,runs.RawFile,'VariableNames',{'SubjectRow','RawFile'}));
    ScannedFIFs = accumarray(scanned.SubjectRow,1,[numel(SubjectKey),1]);
    take = runs.RawAccessible & ~runs.ProvenanceConflict & ~runs.IdentityReview;
    IdentityReview(subjectRows(runs.IdentityReview)) = true;
    AccessibleFIFs = accumarray(subjectRows,double(take),[numel(SubjectKey),1]);
    pairs = unique(table(subjectRows(take),studyNames(take),lower(runs.RunKey(take)), ...
        'VariableNames',{'SubjectRow','Study','RunKey'}));
    if ~isempty(pairs)
        AccessibleRuns = accumarray(pairs.SubjectRow,1,[numel(SubjectKey),1]);
    end
end
Status = repmat("audit_has_no_accessible_fif",numel(SubjectKey),1);
Status(IdentityReview) = "subject_identity_needs_review";
Status(AccessibleRuns>0) = "available_for_review";
Status(Reserved) = "reserved_for_evaluation";
Status(AlreadyInCohort) = "already_in_cohort";
subjects = table(SubjectKey,SubjectId,AlreadyInCohort,Reserved, ...
    ScannedFIFs,AccessibleFIFs,AccessibleRuns,Status);
subjects = sortrows(subjects,{'AccessibleRuns','SubjectKey'},{'descend','ascend'});
end

function [T,studies,identityReview] = inventory_archive(root,existing,reserved,audited,aliases,protectedBases)
assert(isfolder(root),'Clinical archive is unavailable: %s',char(root));
entries = dir(char(root));
entries = entries([entries.isdir]);
directoryNames = string({entries.name})';
entries = entries(~ismember(directoryNames,[".",".."]));
folder = string({entries.name})';
original = subject_key(folder);
key = resolve_alias(original,aliases);
doNotUse = startsWith(original,"donotuse");
uncertain = needs_identity_review(original,aliases) | ismember(key,protectedBases);
flagged = doNotUse | uncertain;
reason = repmat("verify_subject_alias",nnz(flagged),1);
reason(doNotUse(flagged)) = "do_not_use";
paths = strings(size(folder));
if ~isempty(folder), paths = fullfile(string(root),folder); end
identityReview = table(original(flagged),paths(flagged),reason, ...
    'VariableNames',{'FolderKey','ArchivePath','Reason'});
take = valid_id(key) & ~flagged & ~ismember(key,[existing;reserved]);
key = key(take);
ArchivePath = paths(take);
StudyFolders = zeros(numel(key),1);
studyParts = cell(numel(key),1);
hasAudit = ismember(key,audited.SubjectKey(audited.AccessibleRuns>0));
for k = 1:numel(ArchivePath)
    entries = dir(char(ArchivePath(k)));
    names = string({entries([entries.isdir]).name}).';
    dates = parse_study_dates(names);
    keep = ~isnat(dates);
    StudyFolders(k) = nnz(keep);
    if ~hasAudit(k) && any(keep)
        StudyDate = dates(keep);
        StudyPath = fullfile(ArchivePath(k),names(keep));
        SubjectKey = repmat(key(k),nnz(keep),1);
        studyParts{k} = table(SubjectKey,StudyDate,StudyPath);
    end
end
studies = table(strings(0,1),NaT(0,1),strings(0,1), ...
    'VariableNames',{'SubjectKey','StudyDate','StudyPath'});
parts = studyParts(~cellfun(@isempty,studyParts));
if ~isempty(parts)
    studies = sortrows(vertcat(parts{:}),{'StudyDate','SubjectKey'},{'descend','ascend'});
end
keep = StudyFolders>0;
SubjectKey = key(keep);
ArchivePath = ArchivePath(keep);
StudyFolders = StudyFolders(keep);
[SubjectKey,first,group] = unique(SubjectKey);
if isempty(SubjectKey)
    StudyFolders = zeros(0,1);
else
    StudyFolders = accumarray(group,StudyFolders);
end
ArchivePath = ArchivePath(first);
HasAccessibleAudit = ismember(SubjectKey,audited.SubjectKey(audited.AccessibleRuns>0));
NeedsArchiveAudit = ~HasAccessibleAudit;
T = table(SubjectKey,ArchivePath,StudyFolders,HasAccessibleAudit,NeedsArchiveAudit);
T = sortrows(T,{'NeedsArchiveAudit','StudyFolders','SubjectKey'},{'descend','descend','ascend'});
end

function aliases = prepare_aliases(input)
assert(istable(input),'subjectAliases must be a table.');
aliases = table(strings(0,1),strings(0,1),'VariableNames',{'Alias','SubjectID'});
if isempty(input), return; end
assert(all(ismember({'Alias','SubjectID'},input.Properties.VariableNames)), ...
    'subjectAliases requires Alias and SubjectID columns.');
alias = subject_key(input.Alias);
canonical = subject_key(input.SubjectID);
assert(all(valid_id(alias) & valid_id(canonical)) && numel(unique(alias))==numel(alias) && ...
    ~any(ismember(canonical,alias)), ...
    'Each alias must name one canonical subject ID, without identity mappings or chains.');
aliases = table(alias,canonical,'VariableNames',{'Alias','SubjectID'});
end

function key = resolve_alias(key,aliases)
[found,row] = ismember(key,aliases.Alias);
key(found) = aliases.SubjectID(row(found));
end

function [review,bases] = needs_identity_review(key,aliases)
% A year or NOHPI suffix can denote an alternate folder for the same person.
isName = ~cellfun(@isempty,regexp(cellstr(key),'^[a-z]+(?:nohpi)?(?:19|20)\d{2}$|^[a-z]+nohpi$','once'));
review = isName & ~ismember(key,aliases.Alias);
bases = regexprep(key(review),'(?:nohpi)?(?:(?:19|20)\d{2})$|nohpi$','');
end

function dates = parse_study_dates(names)
dates = NaT(size(names));
dates.Format = 'yyyy-MM-dd';
looksDated = ~cellfun(@isempty,regexp(cellstr(names),'^(?:\d{6}|\d{8})$','once'));
for k = find(looksDated(:)).'
    name = char(names(k));
    if numel(name)==6
        try
            dates(k) = datetime(name,'InputFormat','yyMMdd','PivotYear',1970);
        catch ME
            if ~startsWith(ME.identifier,'MATLAB:datetime:'), rethrow(ME); end
        end
    else
        try
            dates(k) = datetime(name,'InputFormat','yyyyMMdd');
        catch ME
            if ~startsWith(ME.identifier,'MATLAB:datetime:'), rethrow(ME); end
        end
    end
end
end

function key = subject_key(value)
key = regexprep(lower(clean_text(value)),'_run_?\d+.*$','');
key = regexprep(key,'[^a-z0-9]','');
end

function value = clean_text(value)
if isnumeric(value)
    missingNumber = ~isfinite(value(:));
    value = string(value(:));
    value(missingNumber) = "";
else
    value = string(value);
end
value = strtrim(value(:));
value(ismissing(value)) = "";
end

function good = valid_id(value)
good = ~ismissing(value) & strlength(value)>0 & ...
    ~ismember(lower(value),["na","nan","none","unknown"]);
end
