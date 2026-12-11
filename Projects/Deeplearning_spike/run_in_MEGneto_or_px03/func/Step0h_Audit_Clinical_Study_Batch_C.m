function R = Step0h_Audit_Clinical_Study_Batch_C(batch,outFile)
% Run the Step0 clinical annotation inventory on exact Step13v study paths.
% Uses the original spontaneous, annotation/FIF pairing and EVE discovery
% rules and writes a Step0-compatible CSV. Annotation contents need QC.

root = "/MEG_data/epilepsy";
assert(istable(batch) && all(ismember({'StudyPath','StudyDate'},batch.Properties.VariableNames)) && ...
    ~isempty(batch),'Supply the Step13v shortlist with StudyPath and StudyDate.');
assert(isdatetime(batch.StudyDate) && all(~isnat(batch.StudyDate)), ...
    'Every shortlisted study needs a valid exam date.');
paths = regexprep(strtrim(string(batch.StudyPath(:))),'/+$','');
assert(all(~ismissing(paths) & startsWith(paths,root+"/")) && ...
    numel(unique(paths))==height(batch),'Supply unique study directories under %s.',root);
relative = extractAfter(paths,strlength(root)+1);
valid = regexp(cellstr(relative),'^[^/]+/[0-9]{6}(?:[0-9]{2})?$','once');
assert(all(~cellfun(@isempty,valid)),'Expected a subject folder followed by a dated study folder.');
subject = extractBefore(relative,"/");
token = extractAfter(relative,"/");
assert(all(token == string(batch.StudyDate,'yyMMdd') | token == string(batch.StudyDate,'yyyyMMdd')), ...
    'A StudyDate does not match its folder date.');
subjectKey = regexprep(lower(subject),'[^a-z0-9]','');
excluded = startsWith(subjectKey,["donotuse","testvahab"]);
assert(~any(excluded),'Remove do-not-use and test subjects from the audit shortlist.');
outFile = string(outFile);
assert(isscalar(outFile) && ~ismissing(outFile),'Supply one output CSV path.');
[parent,~,ext] = fileparts(char(outFile));
assert(strcmpi(ext,'.csv') && (isempty(parent) || isfolder(parent)) && ...
    ~isfile(outFile) && ~isfolder(outFile),'Choose a fresh CSV path in an existing folder.');

fields = {'SubjectId','StudyDate','StudyDateToken','RunFolder','RunKey','ProcessingVariant', ...
    'AnnotationFile','RawFile','CandidateFile','RawFound','CandidateFound','IsSpontaneous', ...
    'EligiblePositive','EligibleHardNegative','AnnotationModified','PotentialDuplicateVariant'};
types = {'string','datetime','string','string','string','string','string','string','string', ...
    'logical','logical','logical','logical','logical','datetime','logical'};
Audit = table('Size',[0,numel(fields)],'VariableTypes',types,'VariableNames',fields);
AvailableStudy = isfolder(paths);
SpontaneousAnnotations = zeros(height(batch),1);
MatchingFIFs = zeros(height(batch),1);
for k = 1:height(batch)
    if ~AvailableStudy(k), continue; end
    files = dir(fullfile(char(paths(k)),'**','*-annot.fif'));
    for j = 1:numel(files)
        file = files(j);
        annotation = string(fullfile(file.folder,file.name));
        if ~contains(lower(annotation),"spont"), continue; end
        [~,folder] = fileparts(file.folder);
        runFolder = string(folder);
        runKey = subject(k)+"|"+token(k)+"|"+runFolder;
        raw = erase(annotation,"-annot.fif")+".fif";
        paired = isfile(raw);
        candidate = find_candidate_file(file.folder,file.name);
        candidateFound = strlength(candidate)>0;
        modified = datetime(file.datenum,'ConvertFrom','datenum');
        row = table(subject(k),batch.StudyDate(k),token(k),runFolder,runKey, ...
            identify_variant(file.name),annotation,raw,candidate,paired,candidateFound,true, ...
            paired,paired && candidateFound,modified,false,'VariableNames',fields);
        Audit = [Audit;row]; %#ok<AGROW>
        SpontaneousAnnotations(k) = SpontaneousAnnotations(k)+1;
        MatchingFIFs(k) = MatchingFIFs(k)+paired;
    end
end
if ~isempty(Audit)
    group = findgroups(Audit.RunKey);
    counts = accumarray(group,1);
    Audit.PotentialDuplicateVariant = counts(group)>1;
    Audit = sortrows(Audit,{'StudyDate','SubjectId','RunFolder'},{'descend','ascend','ascend'});
end
StudyResults = batch;
StudyResults.AvailableStudy = AvailableStudy;
StudyResults.SpontaneousAnnotations = SpontaneousAnnotations;
StudyResults.MatchingFIFs = MatchingFIFs;
Summary = table(height(batch),nnz(AvailableStudy),nnz(SpontaneousAnnotations), ...
    nnz(MatchingFIFs),numel(unique(Audit.SubjectId(Audit.EligiblePositive))), ...
    nnz(Audit.EligiblePositive),nnz(Audit.EligibleHardNegative),nnz(Audit.PotentialDuplicateVariant), ...
    'VariableNames',{'RequestedStudies','AvailableStudies','StudiesWithAnnotations', ...
    'StudiesWithMatchingFIF','SubjectsWithMatchingFIF','EligiblePositiveFiles', ...
    'FilesWithDetectorCandidates','PotentialDuplicateVariantFiles'});
writetable(Audit,outFile);
disp(Summary)
fprintf('Audit saved: %s\n',char(outFile));
R = struct('OutFile',outFile,'Summary',Summary,'StudyResults',StudyResults,'Audit',Audit);
end

function file = find_candidate_file(folder,annotationName)
file = "";
base = erase(annotationName,'-annot.fif');
folders = {folder,fullfile(folder,'spike_detector_out')};
patterns = {[base '_spk*.eve'],'*_spk_DS.eve','*_spk_MR*.eve'};
for i = 1:numel(folders)
    if ~isfolder(folders{i}), continue; end
    for j = 1:numel(patterns)
        hits = dir(fullfile(folders{i},patterns{j}));
        if ~isempty(hits)
            file = string(fullfile(hits(1).folder,hits(1).name));
            return;
        end
    end
end
end

function variant = identify_variant(name)
name = lower(string(name));
if contains(name,'ecgclean_ic_raw')
    variant = "ecgClean_ic";
elseif contains(name,'ecgclean_raw')
    variant = "ecgClean";
elseif contains(name,["_t_sss","_sss"])
    variant = "sss";
else
    variant = "other";
end
end
