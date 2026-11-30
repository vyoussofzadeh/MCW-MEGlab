function I = META_Audit4_Inventory(All,F,opts,cohortIds,filtered)
%META_AUDIT4_INVENTORY Metadata availability and saved-plan epoch counts.
% Internal helper for Pipe_meta_Audit4 v4.1. No signal arrays are loaded.
% Three-argument form ('report', filename, inventory) appends report text.
if nargin==3 && ischar(All) && strcmp(All,'report')
    append_report(F,opts); I = []; return;
end
I = struct();
I.hasPlan = strlength(string(opts.modelPlanFile)) > 0;
P = table();
if I.hasPlan, P = read_model_plan(opts.modelPlanFile); end
planIds = strings(0,1);
if I.hasPlan, planIds = unique(P.Subject); end
ids = unique([F.Subject; cohortIds(:); planIds]);
ids = ids(~ismissing(ids)); % Empty IDs form an explicitly unparsed group.
names = {'Subject','SubjectIDParsed','CohortFilterApplied','InRequestedCohort', ...
    'MetadataFiles','Runs','Raters','MetadataRows','CandidateKeys', ...
    'ValidEpochCandidateKeys','RowsWithInvalidSample','RowsWithUnknownValidity', ...
    'ReadFailedFiles','FilesMissingReviewLabel','ModelPlanAvailable','PlanSubject'};
types = [{'string'} repmat({'logical'},1,3) repmat({'double'},1,10) {'logical','double'}];
I.initialBySubject = table('Size',[0 numel(names)], ...
    'VariableTypes',types,'VariableNames',names);
for ii = 1:numel(ids)
    sid = ids(ii); M = F(F.Subject==sid,:); R = All(All.Subject==sid,:);
    m = metadata_counts(R,M);
    hasPlanSubject = NaN;
    if I.hasPlan, hasPlanSubject = double(ismember(sid,planIds)); end
    I.initialBySubject(end+1,:) = {sid,strlength(sid)>0,filtered, ...
        filtered && ismember(sid,cohortIds),m(1),m(2),numel(unique(M.Rater)), ...
        m(3),m(4),m(5),m(6),m(7),m(8),m(9),I.hasPlan,hasPlanSubject};
end
names = {'Scope','Subjects','Runs','MetadataFiles','MetadataRows', ...
    'CandidateKeys','ValidEpochCandidateKeys','RowsWithInvalidSample', ...
    'RowsWithUnknownValidity','ReadFailedFiles','FilesMissingReviewLabel','UnparsedSubjectFiles'};
I.initialSummary = table('Size',[0 numel(names)], ...
    'VariableTypes',[{'string'} repmat({'double'},1,numel(names)-1)],'VariableNames',names);
I.initialSummary = add_initial_summary(I.initialSummary,"all_supplied_metadata",All,F);
if filtered
    I.initialSummary = add_initial_summary(I.initialSummary,"requested_cohort", ...
        All(All.InCohort,:),F(F.InCohort,:));
end
I.modelBySubject = table(); I.modelBySplit = table(); I.planAudit = table();
if ~I.hasPlan, return; end
if filtered
    Q = P(ismember(P.Subject,cohortIds),:); modelIds = unique(cohortIds);
else
    Q = P; modelIds = planIds;
end
names = {'Subject','Split','Runs','PlannedEpochs','PlannedSpikeEpochs', ...
    'PlannedBackgroundEpochs','ExtractedEpochs','ExtractedSpikeEpochs', ...
    'ExtractedBackgroundEpochs','NotExtractedEpochs','DuplicateEpochRows', ...
    'MetadataFiles','MetadataRuns','MetadataRows','MetadataCandidateKeys'};
I.modelBySubject = table('Size',[0 numel(names)], ...
    'VariableTypes',[{'string','string'} repmat({'double'},1,numel(names)-2)],'VariableNames',names);
for ii = 1:numel(modelIds)
    sid = modelIds(ii); R = Q(Q.Subject==sid,:);
    split = "no_plan_rows";
    if ~isempty(R), split = R.Split(1); end
    v = model_counts(R);
    M = F(F.Subject==sid,:); A = All(All.Subject==sid,:);
    m = metadata_counts(A,M);
    I.modelBySubject(end+1,:) = [{sid,split} num2cell(v(2:end)) num2cell(m(1:4))];
end
names = {'Split','Subjects','Runs','PlannedEpochs','PlannedSpikeEpochs', ...
    'PlannedBackgroundEpochs','ExtractedEpochs','ExtractedSpikeEpochs', ...
    'ExtractedBackgroundEpochs','NotExtractedEpochs','DuplicateEpochRows'};
I.modelBySplit = table('Size',[0 numel(names)], ...
    'VariableTypes',[{'string'} repmat({'double'},1,numel(names)-1)],'VariableNames',names);
for split = ["train","val","test","total"]
    R = Q;
    if split ~= "total", R = Q(Q.Split==split,:); end
    I.modelBySplit(end+1,:) = [{split} num2cell(model_counts(R))];
end
nOutside = 0; nMissing = 0;
if filtered
    nOutside = numel(setdiff(planIds,cohortIds)); nMissing = numel(setdiff(cohortIds,planIds));
end
I.planAudit = table(string(opts.modelPlanFile),filtered,height(P),height(Q), ...
    numel(planIds),numel(unique(Q.Subject)),nOutside,nMissing, ...
    duplicate_epochs(Q),sum(Q.ExtractStatus~="ok"), ...
    'VariableNames',{'PlanSource','CohortFilterApplied','PlanRowsLoaded','PlanRowsInScope', ...
    'PlanSubjectsLoaded','PlanSubjectsInScope','PlanSubjectsOutsideCohort', ...
    'CohortSubjectsMissingPlan','DuplicateEpochRowsInScope','NotExtractedEpochsInScope'});
if nOutside>0 || nMissing>0
    warning('Pipe_meta_Audit4:PlanCohortMismatch', ...
        'Plan/cohort mismatch: %d outside subjects, %d missing cohort subjects. Inspect the plan audit.', ...
        nOutside,nMissing);
end
if duplicate_epochs(Q)>0
    warning('Pipe_meta_Audit4:DuplicateModelEpochs', ...
        'Duplicate Base + CenterSample epoch rows exist. Counts retain rows; resolve before manuscript use.');
end
if any(Q.ExtractStatus~="ok")
    warning('Pipe_meta_Audit4:PlanExtractionIncomplete', ...
        'Some plan rows are not marked ok. Planned counts differ from extracted counts.');
end
end

function T = add_initial_summary(T,scope,A,F)
m = metadata_counts(A,F); ids = unique(F.Subject);
nSubjects = sum(~ismissing(ids) & strlength(ids)>0);
T(end+1,:) = [{scope,nSubjects,m(2),m(1)} num2cell(m(3:9)) ...
    {sum(ismissing(F.Subject) | strlength(F.Subject)==0)}];
end

function v = metadata_counts(A,F)
sampleOk = isfinite(A.Sample) & A.Sample>0 & A.Sample==fix(A.Sample) & A.Sample<=flintmax;
v = [height(F),numel(unique(F.Base)),height(A),candidate_count(A(sampleOk,:)), ...
    candidate_count(A(sampleOk & A.ValidEpoch==1,:)),sum(~sampleOk), ...
    sum(~ismember(A.ValidEpoch,[0 1])),sum(F.Status=="read_or_parse_failed"), ...
    sum(F.NRows>0 & ~F.HasReviewLabel & F.Status~="read_or_parse_failed")];
end

function n = candidate_count(A)
n = height(unique(A(:,{'Base','Sample'})));
end

function v = model_counts(P)
ok = P.ExtractStatus=="ok";
v = [numel(unique(P.Subject)),numel(unique(P.Base)),height(P), ...
    sum(P.Label==1),sum(P.Label==0),sum(ok), ...
    sum(ok & P.Label==1),sum(ok & P.Label==0),sum(~ok),duplicate_epochs(P)];
end

function n = duplicate_epochs(P)
n = height(P)-height(unique(P(:,{'Base','CenterSample'})));
end

function P = read_model_plan(fn)
fn = char(fn); assert(isfile(fn),'Model plan file not found: %s',fn);
[~,~,ext] = fileparts(fn);
if strcmpi(ext,'.mat')
    info = whos('-file',fn);
    assert(any(strcmp({info.name},'Plan')), ...
        'Plan MAT must contain a top-level table named Plan. No signal arrays are loaded.');
    S = load(fn,'Plan'); P = S.Plan;
elseif strcmpi(ext,'.csv')
    P = readtable(fn,'FileType','text','Delimiter',',','NumHeaderLines',0, ...
        'ReadVariableNames',true,'VariableNamingRule','preserve','TextType','string');
else
    error('Pipe_meta_Audit4:PlanFormat','modelPlanFile must be a CSV or MAT file.');
end
assert(istable(P),'Model Plan must be a table.');
required = {'Base','RawFile','Kind','Label','CenterSample','Subject','Split','ExtractStatus'};
assert(all(ismember(required,P.Properties.VariableNames)), ...
    'Expected model-plan columns not found. CSV must have a comma-delimited header on line 1.');
assert(height(P)>0,'The model plan contains no data rows.');
for name = ["Base","RawFile","Kind","Subject","Split","ExtractStatus"]
    P.(name) = strtrim(string(P.(name)));
    assert(all(~ismissing(P.(name)) & strlength(P.(name))>0), ...
        'Model-plan column %s contains missing/empty values.',char(name));
end
for name = ["Subject","Split","Kind","ExtractStatus"], P.(name) = lower(P.(name)); end
for name = ["Label","CenterSample"]
    x = P.(name);
    if isnumeric(x) || islogical(x), x = double(x); else, x = str2double(string(x)); end
    assert(iscolumn(x) && all(isfinite(x)),'Model-plan %s must be finite numeric values.',char(name));
    P.(name) = x;
end
assert(all(ismember(P.Label,[0 1])),'Model plan must have binary Label values 0/1.');
assert(all(P.CenterSample>0 & P.CenterSample==fix(P.CenterSample) & P.CenterSample<=flintmax), ...
    'Model-plan CenterSample must contain positive integer sample indices.');
assert(all(ismember(P.Split,["train","val","test"])), ...
    'Model-plan Split must be train, val, or test.');
assert(all(P.Kind(P.Label==0)=="random_background"), ...
    'Label=0 includes non-background kinds. Do not report rejected candidates as sampled background.');
assert(all(P.Kind(P.Label==1)=="reviewer_spike"), ...
    'Label=1 includes unexpected kinds; verify model-plan semantics.');
for sid = unique(P.Subject)'
    assert(numel(unique(P.Split(P.Subject==sid)))==1, ...
        'A model-plan subject appears in multiple splits; resolve leakage before summarizing.');
end
for base = unique(P.Base)'
    assert(numel(unique(P.Subject(P.Base==base)))==1, ...
        'A model-plan Base maps to multiple subjects.');
end
end

function append_report(fn,I)
fid = fopen(fn,'a'); assert(fid>0,'Cannot append inventory report: %s',fn);
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'\nInitial availability and model dataset inventory\n');
fprintf(fid,['Initial means all metadata found under the supplied root and configured raters, ' ...
    'before the subject filter. It is not a census of all raw MEG recordings.\n' ...
    'Metadata rows include repeated reviewer copies and invalid/seed rows.\n' ...
    'Candidate keys use exact Base + positive integer sample, counted once across reviewers.\n' ...
    'ValidEpochCandidateKeys have at least one explicit valid_epoch=1 row. This indicates ' ...
    'extractability, not clinical acceptance. Neither count establishes reviewed candidates.\n' ...
    'UnparsedSubjectFiles and ReadFailedFiles flag incomplete inventory information.\n' ...
    'No recording-duration estimate is made. Counts from different stages are not subtracted ' ...
    'as exclusions because their units and source populations differ.\n']);
for ii = 1:height(I.initialSummary)
    T = I.initialSummary(ii,:);
    fprintf(fid,'%s: subjects=%d, runs=%d, files=%d, loaded rows=%d, candidate keys=%d, read failures=%d.\n', ...
        char(T.Scope),T.Subjects,T.Runs,T.MetadataFiles,T.MetadataRows,T.CandidateKeys,T.ReadFailedFiles);
end
if ~I.hasPlan
    fprintf(fid,'Model plan not supplied: model counts are unavailable, not zero. Set opts.modelPlanFile.\n');
    return;
end
fprintf(fid,'Model plan source: %s\n',char(I.planAudit.PlanSource));
fprintf(fid,['Model summaries use the requested subject filter when provided. Successful extraction ' ...
    'means ExtractStatus=ok in the saved plan, not a reinspection of signal arrays.\n' ...
    'Background counts require Kind=random_background and Label=0. They are not reviewer rejections.\n' ...
    'Plan provenance alone does not prove that a particular fitted model used this exact file.\n']);
for ii = 1:height(I.modelBySplit)
    T = I.modelBySplit(ii,:);
    fprintf(fid,['%s: subjects=%d, planned=%d, extracted=%d, extracted spike=%d, ' ...
        'extracted background=%d, not extracted=%d.\n'],char(T.Split),T.Subjects, ...
        T.PlannedEpochs,T.ExtractedEpochs,T.ExtractedSpikeEpochs, ...
        T.ExtractedBackgroundEpochs,T.NotExtractedEpochs);
end
fprintf(fid,'Plan subjects outside cohort=%d; cohort subjects missing plan=%d; duplicate epoch rows=%d.\n', ...
    I.planAudit.PlanSubjectsOutsideCohort,I.planAudit.CohortSubjectsMissingPlan,I.planAudit.DuplicateEpochRowsInScope);
fprintf(fid,['ModelBySubject includes zero-plan cohort members. InitialBySubject includes all metadata ' ...
    'subjects plus cohort/plan subjects even if they have no metadata.\n' ...
    'Per-subject files contain identifiers: keep them internal; publish aggregates only.\n' ...
    'Combined training/validation/test results are descriptive. Independent held-out performance ' ...
    'must use the test split. Reviewer agreement remains a separate analysis.\n']);
end
