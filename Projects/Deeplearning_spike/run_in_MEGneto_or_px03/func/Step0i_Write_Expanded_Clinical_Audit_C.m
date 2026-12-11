function R = Step0i_Write_Expanded_Clinical_Audit_C(Ccombined,outFile)
% Export selected Step13v candidates as a Step0-compatible clinical audit.
% Retain source metadata and accept an existing output only if it matches.

assert(isstruct(Ccombined) && isscalar(Ccombined) && isfield(Ccombined,'CandidateRuns'), ...
    'ClinicalAudit:Inventory','Supply the combined Step13v inventory.');
runs = Ccombined.CandidateRuns;
identity = {'SubjectId','RawFile','RunKey','ProcessingVariant'};
required = [identity,{'SubjectKey','AuditFile','AuditRow'}];
assert(istable(runs) && all(ismember(required,runs.Properties.VariableNames)), ...
    'ClinicalAudit:Inventory','CandidateRuns is missing source audit or identity fields.');
assert(height(runs)>0,'ClinicalAudit:Inventory','The inventory has no candidate runs.');
assert(isnumeric(runs.AuditRow) && iscolumn(runs.AuditRow) && ...
    all(isfinite(runs.AuditRow) & runs.AuditRow>=1 & runs.AuditRow==fix(runs.AuditRow)), ...
    'ClinicalAudit:Inventory','CandidateRuns requires positive integer source row numbers.');
assert_clean_candidates(runs);

outFile = string(outFile);
assert(isscalar(outFile) && ~ismissing(outFile) && strlength(strtrim(outFile))>0, ...
    'ClinicalAudit:Output','Supply one output CSV path.');
[parent,~,extension] = fileparts(char(outFile));
if isempty(parent), parent = pwd; end
assert(strcmpi(extension,'.csv') && isfolder(parent) && ~isfolder(outFile), ...
    'ClinicalAudit:Output','Choose a CSV path in an existing output folder.');

fields = {'SubjectId','StudyDate','StudyDateToken','RunFolder','RunKey','ProcessingVariant', ...
    'AnnotationFile','RawFile','CandidateFile','RawFound','CandidateFound','IsSpontaneous', ...
    'EligiblePositive','EligibleHardNegative','AnnotationModified','PotentialDuplicateVariant'};
source = string(runs.AuditFile);
sourceFiles = unique(source,'stable');
if isfield(Ccombined,'AuditFiles')
    recorded = string(Ccombined.AuditFiles);
    sourceFiles = unique([sourceFiles;recorded(:)],'stable');
end
assert(all(~ismissing(sourceFiles) & strlength(strtrim(sourceFiles))>0) && ...
    all(isfile(sourceFiles)) && ~any(path_key(sourceFiles)==path_key(outFile)), ...
    'ClinicalAudit:Source','All source audits must be available and distinct from the output.');
candidateRaw = strtrim(string(runs.RawFile));
assert(all(~ismissing(candidateRaw) & strlength(candidateRaw)>0) && all(isfile(candidateRaw)), ...
    'ClinicalAudit:FIF','At least one candidate FIF is unavailable.');
candidateKeys = string(runs.SubjectKey);
assert(all(~ismissing(candidateKeys) & strlength(strtrim(candidateKeys))>0), ...
    'ClinicalAudit:Inventory','A candidate is missing its canonical subject ID.');

selected = array2table(strings(height(runs),numel(fields)),'VariableNames',fields);
claims = selected([],:);
rawKeys = path_key(candidateRaw);
for k = 1:numel(sourceFiles)
    audit = read_audit(sourceFiles(k),fields);
    matched = ismember(path_key(audit.RawFile),rawKeys);
    claims = [claims;audit(matched,:)]; %#ok<AGROW>
    take = source==sourceFiles(k);
    if ~any(take), continue; end
    row = runs.AuditRow(take);
    assert(all(row<=height(audit)),'ClinicalAudit:SourceRow', ...
        'A selected row no longer exists in source audit %d.',k);
    recovered = audit(row,:);
    for j = 1:numel(identity)
        field = identity{j};
        actual = strtrim(recovered.(field));
        expected = strtrim(string(runs.(field)));
        expected = expected(take);
        assert(all(~ismissing(expected) & actual==expected),'ClinicalAudit:SourceRow', ...
            'Source audit %d changed for selected field %s.',k,field);
    end
    selected(take,:) = recovered;
end
eligible = is_true(selected.RawFound) & is_true(selected.EligiblePositive);
annotation = strtrim(selected.AnnotationFile);
hasAnnotation = strlength(annotation)>0 & isfile(annotation);
assert(all(eligible & hasAnnotation),'ClinicalAudit:Annotation', ...
    'A selected row lacks an eligible raw FIF and accessible annotation pair.');

provenance = [identity,{'AnnotationFile','StudyDateToken','RunFolder'}];
claimData = claims(:,provenance);
claimData.RawFile = path_key(claimData.RawFile);
claimData.AnnotationFile = path_key(claimData.AnnotationFile);
for j = 1:numel(provenance)
    field = provenance{j};
    claimData.(field) = strtrim(claimData.(field));
end
claimData = unique(claimData);
assert(height(claimData)==numel(unique(claimData.RawFile)), ...
    'ClinicalAudit:Provenance','A selected FIF has conflicting identities or annotation pairs across source audits.');

[~,keep,group] = unique(rawKeys,'stable');
identityClaims = unique(table(group,candidateKeys));
assert(height(identityClaims)==numel(keep), ...
    'ClinicalAudit:Provenance','A selected FIF has multiple canonical subject IDs.');
audit = selected(keep,:);
reused = isfile(outFile);
if reused
    assert(isequal(read_audit(outFile,fields),audit),'ClinicalAudit:Output', ...
        'The existing output differs from the selected audit. Choose a new CSV path.');
else
    temporary = string(tempname(parent)) + ".csv";
    cleanup = onCleanup(@() delete_if_present(temporary)); %#ok<NASGU>
    writetable(audit,temporary);
    assert(~isfile(outFile) && ~isfolder(outFile),'ClinicalAudit:Output', ...
        'The output path appeared during export. Verify it by rerunning the command.');
    [written,message] = movefile(temporary,outFile);
    assert(written,'ClinicalAudit:Output','Could not save the new audit. %s',message);
end

Summary = table(height(runs),height(runs)-height(audit),height(audit), ...
    numel(unique(candidateKeys(keep))),numel(unique(source)),reused, ...
    'VariableNames',{'CandidateRows','DuplicateFIFRows','ExportedFIFs', ...
    'ExportedSubjects','SourceAudits','ReusedOutput'});
R = struct('AuditFile',outFile,'Summary',Summary);
disp(Summary)
fprintf('Expanded clinical audit: %s\n',char(outFile));
end

function assert_clean_candidates(runs)
flags = {'AlreadyInCohort','Reserved','IdentityReview','ProvenanceConflict'};
for k = 1:numel(flags)
    if ismember(flags{k},runs.Properties.VariableNames)
        assert(islogical(runs.(flags{k})) && ~any(runs.(flags{k})), ...
            'ClinicalAudit:Inventory','CandidateRuns contains excluded rows flagged as %s.',flags{k});
    end
end
end

function T = read_audit(file,fields)
opts = detectImportOptions(file,'TextType','string');
assert(all(ismember(fields,opts.VariableNames)), ...
    'ClinicalAudit:Schema','Clinical audit source is missing required Step0 fields.');
opts = setvartype(opts,fields,'string');
opts.SelectedVariableNames = fields;
T = readtable(file,opts);
T = T(:,fields);
for k = 1:numel(fields)
    values = T.(fields{k});
    values(ismissing(values)) = "";
    T.(fields{k}) = values;
end
end

function tf = is_true(value)
tf = ismember(lower(strtrim(value)),["1","true","yes"]);
end

function key = path_key(path)
key = strtrim(string(path));
if ispc
    key = lower(replace(key,char(92),"/"));
end
end

function delete_if_present(path)
if isfile(path), delete(path); end
end
