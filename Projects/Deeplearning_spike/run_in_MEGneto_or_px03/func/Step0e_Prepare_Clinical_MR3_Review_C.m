function P = Step0e_Prepare_Clinical_MR3_Review_C(opts)
% Prepare a review CSV and matching native-clock EVE files from a completed
% MR3 queue, or subtract the approved clinical marks in reference mode.
% No FIF waveform data are read.
%
% Required: datasetFile (original combined Step13b MAT) and mr3ReviewFile
% (clinical_mr3_plan.mat or clinical_mr3_review_queue.csv from Step0d).
% Optional: allClinicalMarksFile (defaults to the original Step0b pool),
% outDir (parent of a fresh output folder), guardSec (.15), maxPerRun (Inf),
% referenceSubtraction (false). Reference mode uses a 50-ms native-clock
% event match and then checks the full model window against all known marks.
% Pass the labeled review CSV or the reference-negative MAT to Step13q.

assert(isstruct(opts) && isscalar(opts),'Supply one options struct.');
o = struct('datasetFile','','mr3ReviewFile','','allClinicalMarksFile','', ...
    'outDir','','guardSec',0.15,'maxPerRun',Inf,'referenceSubtraction',false);
fields = fieldnames(opts);
for k = 1:numel(fields)
    assert(isfield(o,fields{k}),'Unknown option: %s',fields{k});
    o.(fields{k}) = opts.(fields{k});
end
validateattributes(o.guardSec,{'numeric'},{'scalar','real','finite','nonnegative'});
assert(isscalar(o.referenceSubtraction) && ismember(o.referenceSubtraction,[0 1]), ...
    'referenceSubtraction must be true or false.');
matchToleranceSec = 0.050;
if ~isequal(o.maxPerRun,Inf)
    validateattributes(o.maxPerRun,{'numeric'},{'scalar','real','finite','integer','positive'});
end
assert(isfile(o.datasetFile),'Supply the existing Step13b combined datasetFile.');
assert(isfile(o.mr3ReviewFile),'MR3 review input not found: %s',char(o.mr3ReviewFile));

D = load(o.datasetFile,'ClinicalEpochs','subject_id_train','subject_id_val', ...
    'subject_id_test','buildInfo','FsModel');
assert(isfield(D,'buildInfo') && D.buildInfo.complete && ...
    isfield(D.buildInfo,'clinicalAddition') && D.FsModel==200 && ...
    isequal(D.buildInfo.windowSec,[-0.25 0.50]), ...
    'Use the completed combined C dataset with original clinical positives.');
C = D.ClinicalEpochs;
kept = C(logical(C.Keep),:);
owners = unique(table(path_key(kept.raw_file),patient_key(kept.subject_key), ...
    'VariableNames',{'RawKey','PatientKey'}));
assert(~isempty(owners) && numel(unique(owners.RawKey))==height(owners) && ...
    all(strlength(owners.RawKey)>0 & strlength(owners.PatientKey)>0), ...
    'Each kept clinical raw recording must have one patient owner.');
heldOut = patient_key([D.subject_id_val(:); D.subject_id_test(:)]);
assert(all(ismember(owners.PatientKey,patient_key(D.subject_id_train))) && ...
    ~any(ismember(owners.PatientKey,heldOut)), ...
    'Check clinical training ownership and patient splits in the source dataset.');

marksFile = char(o.allClinicalMarksFile);
if isempty(marksFile) && isfield(D.buildInfo.clinicalAddition,'poolFile')
    marksFile = fullfile(fileparts(D.buildInfo.clinicalAddition.poolFile),'all_clinical_marks.csv');
end
assert(isfile(marksFile), ...
    'Supply allClinicalMarksFile from the original Step0b pool. Looked for: %s',marksFile);
A = readtable(marksFile,'Delimiter',',','ReadVariableNames',true,'TextType','string');
assert(all(ismember({'raw_file','onset_local_seconds'},A.Properties.VariableNames)), ...
    'ClinicalMR3:MarkColumns', ...
    'Expected raw_file and onset_local_seconds in %s. Read these columns: %s.', ...
    marksFile,strjoin(A.Properties.VariableNames,', '));
markKeys = path_key(A.raw_file);
assert(all(ismember(owners.RawKey,markKeys)), ...
    'The clinical mark inventory must cover every kept training recording.');
approvedKeys = path_key(C.raw_file);
approvedTimes = numeric_column(C.onset_local_seconds);
knownKeys = [markKeys; approvedKeys];
knownTimes = [numeric_column(A.onset_local_seconds); approvedTimes];
relevant = ismember(knownKeys,owners.RawKey);
assert(all(isfinite(knownTimes(relevant)) & knownTimes(relevant)>=0), ...
    'Known marks must have valid recording-local times.');

Q = read_mr3_queue(char(o.mr3ReviewFile));
required = {'ReviewID','PatientID','RawFile','DetectorFIF','CandidateEve','DetectorHz', ...
    'FirstSample','CandidateSampleAbsolute','CenterSec','ReviewFromSec','ReviewToSec', ...
    'ReviewLabel','Reviewer'};
missingFields = setdiff(required,Q.Properties.VariableNames,'stable');
assert(isempty(missingFields),'ClinicalMR3:QueueColumns', ...
    'Missing MR3 queue columns in %s: %s. Use the original clinical_mr3_plan.mat from Step0d.', ...
    char(o.mr3ReviewFile),strjoin(missingFields,', '));
numericFields = {'DetectorHz','FirstSample','CandidateSampleAbsolute', ...
    'CenterSec','ReviewFromSec','ReviewToSec'};
for k = 1:numel(numericFields)
    name = numericFields{k};
    Q.(name) = numeric_column(Q.(name));
end
assert(all(ismissing(Q.ReviewLabel) | strlength(strtrim(string(Q.ReviewLabel)))==0) && ...
    all(ismissing(Q.Reviewer) | strlength(strtrim(string(Q.Reviewer)))==0), ...
    'Use the original unlabeled queue. Preserve decisions in the reviewed CSV.');
assert(all(~ismissing(Q.ReviewID) & strlength(string(Q.ReviewID))>0) && ...
    numel(unique(Q.ReviewID))==height(Q), 'MR3 review IDs must be unique.');
Q.ReviewLabel = strings(height(Q),1);
Q.Reviewer = strings(height(Q),1);
Q.Source = repmat("classic_MR3",height(Q),1);
Q.ReviewEve = strings(height(Q),1);
rawKeys = path_key(Q.RawFile);
[matched,index] = ismember(rawKeys,owners.RawKey);
patients = patient_key(Q.PatientID);
aligned = false(height(Q),1);
aligned(matched) = patients(matched)==owners.PatientKey(index(matched));
runKeys = unique(rawKeys(aligned),'stable');
nRuns = numel(runKeys);
groups = cell(nRuns,1);
selected = false(height(Q),1);
blocked = false(height(Q),1);
matchedEvent = false(height(Q),1);
referenceEvents = cell(nRuns,1);

for k = 1:nRuns
    rows = find(aligned & rawKeys==runKeys(k));
    fs = Q.DetectorHz(rows(1));
    first = Q.FirstSample(rows(1));
    absolute = Q.CandidateSampleAbsolute(rows);
    centers = Q.CenterSec(rows);
    assert(isfinite(fs) && fs>0 && isfinite(first) && first==fix(first) && ...
        all(Q.DetectorHz(rows)==fs & Q.FirstSample(rows)==first) && ...
        numel(unique(Q.DetectorFIF(rows)))==1 && ...
        all(isfinite(absolute) & absolute==fix(absolute) & absolute>=first) && ...
        all(isfinite(centers) & abs(centers-(absolute-first)/fs)<1e-8), ...
        'MR3 queue has inconsistent FIF timing for %s.',char(runKeys(k)));
    if o.referenceSubtraction
        marks = unique(approvedTimes(approvedKeys==runKeys(k)));
        [hit,counts] = compare_events(centers,marks,matchToleranceSec);
        matchedEvent(rows) = hit;
        referenceEvents{k} = table(repmat(Q.RawFile(rows(1)),numel(marks),1), ...
            marks,counts,'VariableNames',{'RawFile','MarkedSec','MatchingCandidates'});
    end
    known = unique(knownTimes(knownKeys==runKeys(k)));
    modelCenter = round(centers*D.FsModel)/D.FsModel;
    bounds = modelCenter + D.buildInfo.windowSec;
    blocked(rows) = any(known.'>=bounds(:,1)-o.guardSec-1e-9 & ...
        known.'<=bounds(:,2)+o.guardSec+1e-9,2);
    rows = rows(~blocked(rows) & ~matchedEvent(rows));
    [~,order] = sort(Q.CandidateSampleAbsolute(rows));
    rows = rows(order);
    % Keep one row per native sample. Optional cap spreads reviews across
    % the chronological candidate list instead of taking only early events.
    [~,distinct] = unique(Q.CandidateSampleAbsolute(rows),'stable');
    rows = rows(distinct);
    if numel(rows)>o.maxPerRun
        positions = ceil(((1:o.maxPerRun)-0.5)*numel(rows)/o.maxPerRun);
        rows = rows(positions);
    end
    groups{k} = rows;
    selected(rows) = true;
end

parent = char(o.outDir);
if isempty(parent), parent = fileparts(char(o.mr3ReviewFile)); end
if isempty(parent), parent = pwd; end
if ~isfolder(parent), mkdir(parent); end
[ok,root] = fileattrib(parent);
assert(ok && isscalar(root) && root.directory,'Cannot resolve review output directory.');
outDir = tempname(root.Name);
mkdir(outDir);
if o.referenceSubtraction
    ReferenceComparison = Q(:,{'ReviewID','PatientID','RawFile','DetectorFIF','CandidateEve', ...
        'DetectorHz','FirstSample','CandidateSampleAbsolute','CenterSec'});
    ReferenceComparison.MatchedTrainingRecording = aligned;
    ReferenceComparison.MatchedApprovedMark = matchedEvent;
    ReferenceComparison.KnownMarkInWindowPlusGuard = blocked;
    ReferenceComparison.SelectedReferenceNegative = selected;
    ReferenceEvents = vertcat(referenceEvents{:});
    if isempty(ReferenceEvents)
        ReferenceEvents = table(strings(0,1),zeros(0,1),zeros(0,1), ...
            'VariableNames',{'RawFile','MarkedSec','MatchingCandidates'});
    end
    ReferenceNegatives = sortrows(Q(selected,:),{'RawFile','CenterSec'});
    ReferenceNegatives.ReferenceLabel = zeros(height(ReferenceNegatives),1);
    ReferenceNegatives.Source = repmat("clinical_mr3_reference_unmatched",height(ReferenceNegatives),1);
    ReferenceNegatives.ReviewEve = [];
    ReferenceInfo = struct('Version','clinical_mr3_reference_subtraction_v1', ...
        'DatasetFile',char(o.datasetFile),'AllClinicalMarksFile',marksFile, ...
        'MR3QueueFile',char(o.mr3ReviewFile),'EventMatchToleranceSec',matchToleranceSec, ...
        'GuardSec',o.guardSec,'MaxPerRun',o.maxPerRun);
    summary = table(height(Q),nnz(aligned),nnz(matchedEvent),nnz(aligned & ~matchedEvent), ...
        nnz(blocked & ~matchedEvent),height(ReferenceNegatives), ...
        numel(unique(ReferenceNegatives.RawFile)), ...
        'VariableNames',{'InputCandidates','TrainingCandidates','MatchedApprovedMark', ...
        'UnmatchedCandidates','UnmatchedNearKnownMark','SelectedNoSpike','SelectedRecordings'});
    referenceFile = fullfile(outDir,'clinical_mr3_reference_negatives.mat');
    save(referenceFile,'ReferenceNegatives','ReferenceInfo','ReferenceComparison','ReferenceEvents','summary','-v7.3');
    disp(summary);
    fprintf('MR3 reference-negative epochs to extract: %s\n',referenceFile);
    P = struct('OutDir',outDir,'ReferenceNegativeFile',referenceFile, ...
        'AllClinicalMarksFile',marksFile,'DatasetFile',char(o.datasetFile), ...
        'GuardSec',o.guardSec,'Summary',summary,'Queue',ReferenceNegatives);
    return;
end
for k = find(~cellfun(@isempty,groups)).'
    rows = groups{k};
    j = rows(1);
    [~,stem] = fileparts(char(Q.DetectorFIF(j)));
    eve = fullfile(outDir,sprintf('%04d_%s_mr3_review.eve',k,stem));
    write_review_eve(eve,Q.FirstSample(j),Q.CandidateSampleAbsolute(rows),Q.DetectorHz(j));
    Q.ReviewEve(rows) = string(eve);
end
reviewFile = fullfile(outDir,'clinical_mr3_review_to_label.csv');
Q = sortrows(Q(selected,:),{'RawFile','CenterSec'});
writetable(Q,reviewFile);
summary = table(numel(matched),nnz(matched),nnz(aligned),nnz(blocked),height(Q), ...
    numel(unique(Q.RawFile)), 'VariableNames',{'InputCandidates','MatchedRecording', ...
    'MatchedPatient','NearKnownMark','QueuedWindows','QueuedRecordings'});
disp(summary);
fprintf('Clinical MR3 review CSV: %s\n',reviewFile);
P = struct('OutDir',outDir,'ReviewFile',reviewFile,'AllClinicalMarksFile',marksFile, ...
    'DatasetFile',char(o.datasetFile),'GuardSec',o.guardSec,'Summary',summary,'Queue',Q);
end

function [matched,counts] = compare_events(centers,marks,tolerance)
% Compare every candidate to the approved marks on the recording-local clock.
within = abs(centers(:)-marks(:).') <= tolerance+1e-9;
matched = any(within,2);
counts = sum(within,1).';
end

function Q = read_mr3_queue(path)
[~,~,extension] = fileparts(path);
switch lower(extension)
    case '.mat'
        saved = load(path,'R');
        assert(isfield(saved,'R') && isstruct(saved.R) && isscalar(saved.R) && ...
            isfield(saved.R,'Queue') && istable(saved.R.Queue), ...
            'Expected R.Queue in the Step0d clinical_mr3_plan.mat: %s',path);
        Q = saved.R.Queue;
    case '.csv'
        Q = readtable(path,'Delimiter',',','ReadVariableNames',true,'TextType','string');
    otherwise
        error('ClinicalMR3:QueueFile','Supply clinical_mr3_plan.mat or clinical_mr3_review_queue.csv.');
end
end

function write_review_eve(path,first,samples,fs)
[fid,message] = fopen(path,'w');
assert(fid>0,'Could not write review EVE: %s',message);
cleanup = onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%d\t%.9f\t0\t0\ttest\n',first,first/fs);
fprintf(fid,'%d\t%.9f\t0\t5555\n',[samples.';samples.'/fs]);
end

function value = numeric_column(value)
if isnumeric(value)
    value = double(value(:));
else
    value = str2double(string(value(:)));
end
end

function key = path_key(value)
key = replace(strtrim(string(value(:))),"\","/");
windows = ~cellfun(@isempty,regexp(cellstr(key),'^(?:[A-Za-z]:/|//)','once'));
key(windows) = lower(key(windows));
end

function key = patient_key(value)
key = regexprep(lower(strtrim(string(value(:)))),'\s+','');
key = regexprep(key,'_run_?[0-9]+.*$','');
key = regexprep(key,'[^a-z0-9]','');
end
