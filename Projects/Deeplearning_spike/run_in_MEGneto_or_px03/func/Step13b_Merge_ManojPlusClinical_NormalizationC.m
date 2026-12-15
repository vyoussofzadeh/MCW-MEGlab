function results = Step13b_Merge_ManojPlusClinical_NormalizationC(opts)
% Append clinical positives to a copy of experiment C.
% Supply manojDatasetFile, poolFile, outFile, and either a reviewFile
% or a planFile. A plan takes precedence and requires clinicalQCConfirmed
% for extraction. dryRun defaults true. This pilot takes new patients only.
% Set appendToCombined=true to use an existing Step13b output as the input
% manojDatasetFile, before clinical background or MR3 negatives are added.
% Completed runs are saved in <outFile>.parts. Retry with the same options
% and outFile to reuse them. The final dataset is assembled after extraction.

required = {'manojDatasetFile','poolFile','outFile'};
assert(all(isfield(opts,required)), 'Supply Manoj, pool, and output paths.');
if ~isfield(opts,'dryRun'), opts.dryRun = true; end
if ~isfield(opts,'appendToCombined'), opts.appendToCombined = false; end
validateattributes(opts.appendToCombined,{'logical'},{'scalar'});
planMode = isfield(opts,'planFile') && strlength(string(opts.planFile)) > 0;
if planMode
    selectionFile = opts.planFile;
    approvalMode = 'confirmed_clinical_plan';
else
    assert(isfield(opts,'reviewFile'), 'Supply a planFile or reviewFile.');
    selectionFile = opts.reviewFile;
    approvalMode = 'individual_event_reviews';
end
assert(isfile(opts.manojDatasetFile) && isfile(opts.poolFile) && ...
    isfile(selectionFile), 'One or more input files could not be found.');
inputPaths = {char(opts.manojDatasetFile),char(opts.poolFile),char(selectionFile)};
if ~opts.dryRun
    inputStamps = stamp_files(inputPaths);
end

D = load(opts.manojDatasetFile, 'normalizationC','preprocessSpec','buildInfo', ...
    'chanLabels','y_train','y_val','y_test','subject_id_train','subject_id_val', ...
    'subject_id_test','base_train','event_uid_train');
assert(strcmp(D.normalizationC.version,'run_type_robust_v1') && D.buildInfo.complete && ...
    isequal(D.preprocessSpec.bpFreq,[1 70]) && ...
    strcmp(D.preprocessSpec.lineNoiseMethod,'notch') && ...
    isequal(D.buildInfo.windowSec,[-0.25 0.5]), ...
    'Expected a completed 1–70 Hz notch Normalization C dataset.');

nOriginal = numel(D.y_train);
nPriorClinical = 0;
priorTrainingSource = repmat("manoj_reviewer",nOriginal,1);
isCombined = isfield(D.buildInfo,'clinicalAddition');
assert(isCombined == opts.appendToCombined, 'ClinicalAppend:Source', ...
    ['Use a Manoj-only input by default. Set appendToCombined=true for an ' ...
    'existing Step13b combined dataset.']);
if opts.appendToCombined
    prior = read_combined_source(opts.manojDatasetFile,D);
    priorTrainingSource = prior.training_source;
    nPriorClinical = nnz(priorTrainingSource == "clinical_report_positive");
end

P = readtable(opts.poolFile,'TextType','string');
Q = readtable(selectionFile,'TextType','string');
poolColumns = {'event_uid','subject','run','raw_file','onset_local_seconds', ...
    'candidate_for_training_after_qc'};
assert(all(ismember(poolColumns,P.Properties.VariableNames)) && ...
    ismember('event_uid',Q.Properties.VariableNames), ...
    'Pool or selection CSV does not have the required columns.');
pUID = string(P.event_uid);
qUID = string(Q.event_uid);
assert(all(valid_id(pUID)) && all(valid_id(qUID)) && ...
    numel(unique(pUID)) == height(P) && numel(unique(qUID)) == height(Q), ...
    'Pool and selection event IDs must be nonempty and unique.');
[known, poolRow] = ismember(qUID,pUID);
assert(all(known), 'The selection includes an event UID absent from this pool.');
if planMode
    assert(ismember('clinical_split',Q.Properties.VariableNames), ...
        'The clinical plan needs a clinical_split column.');
    roles = lower(strtrim(string(Q.clinical_split)));
    assert(all(valid_id(roles)), 'The clinical plan contains missing split roles.');
    selected = roles == "train";
    planSubjects = subject_key(P.subject(poolRow));
    assert(isempty(intersect(planSubjects(selected),planSubjects(~selected))), ...
        'A clinical subject occurs in both train and another plan split.');
else
    reviewColumns = {'timing_alignment_reviewed','label_reviewed'};
    assert(all(ismember(reviewColumns,Q.Properties.VariableNames)), ...
        'The review queue needs the timing and label review columns.');
    selected = yes(Q.timing_alignment_reviewed) & yes(Q.label_reviewed);
end
C = P(poolRow(selected),:);
C.subject_key = subject_key(C.subject);
assert(all(valid_id(C.subject_key)), 'A reviewed clinical subject ID is missing.');
sourceSubjects = [string(D.subject_id_train(:)); string(D.subject_id_val(:)); ...
    string(D.subject_id_test(:))];
sourceIDs = subject_key(sourceSubjects);
assert(all(valid_id(sourceIDs)), 'An existing dataset subject ID is missing.');
eligible = yes(C.candidate_for_training_after_qc);
overlap = ismember(C.subject_key,sourceIDs);
C = C(eligible & ~overlap,:);
C.onset_local_seconds = str2double(string(C.onset_local_seconds));
assert(all(isfinite(C.onset_local_seconds) & C.onset_local_seconds >= 0), ...
    'A selected candidate has invalid recording-relative timing.');
assert(~any(ismember(string(C.event_uid),string(D.event_uid_train))), ...
    'A selected clinical event UID is already present in the source training data.');
C.Keep = false(height(C),1);
C.Reason = strings(height(C),1);
C.output_array_row = nan(height(C),1);
C.ScaleMag = nan(height(C),1);
C.ScaleGrad = nan(height(C),1);
if opts.appendToCombined
    C = align_clinical_columns(C,prior.ClinicalEpochs);
    assert(~any(ismember(string(C.event_uid), ...
        [string(prior.ClinicalEpochs.event_uid); prior.HeldOutUID])), ...
        'ClinicalAppend:EventUID', 'A new clinical event UID occurs in the source provenance.');
end

results = struct('nSelected',nnz(selected),'approvalMode',approvalMode,'nIneligible',nnz(~eligible), ...
    'nOverlappingEligible',nnz(eligible & overlap),'nPlanned',height(C), ...
    'nPlannedSubjects',numel(unique(C.subject_key)),'nPriorClinicalTrain',nPriorClinical, ...
    'nAdded',0, ...
    'outFile',char(opts.outFile));
fprintf(['Selected by %s: %d | failed automated eligibility: %d | ' ...
    'eligible but already represented in the source dataset: %d\n'], ...
    approvalMode,results.nSelected,results.nIneligible,results.nOverlappingEligible);
fprintf('Planned additions: %d clinical positives from %d new subjects.\n', ...
    results.nPlanned,results.nPlannedSubjects);
fprintf('Original counts: train %d | val %d | test %d.\n', ...
    numel(D.y_train),numel(D.y_val),numel(D.y_test));
if opts.dryRun
    fprintf('Dry run only. No dataset was written.\n');
    return
end

if planMode
    assert(isfield(opts,'clinicalQCConfirmed') && isequal(opts.clinicalQCConfirmed,true), ...
        'Set clinicalQCConfirmed=true only after confirming QC for the selected clinical plan.');
end
assert(height(C)>0,'No eligible clinical marks in the selected plan or review queue.');
assert(all(isfile(C.raw_file)),'A selected clinical recording is unavailable on this host.');
assert(~isfile(opts.outFile) && ~isfolder(opts.outFile), ...
    'Output already exists. Choose a fresh path.');
legacyStage = [char(opts.outFile) '.building.mat'];
assert(~isfile(legacyStage) && ~isfolder(legacyStage), 'ClinicalPositive:LegacyStage', ...
    ['This output has a legacy staging artifact without recording checkpoints: %s. ' ...
     'Choose a fresh outFile to start a restartable build.'],legacyStage);

if exist('ft_preprocessing','file')~=2
    addpath('/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022');
    ft_defaults;
end
assert(exist('SpikeScout_Prepare_Run_C','file')==2 && ...
    exist('SpikeScout_Epochs_C','file')==2, 'Add the Experiment C helpers to the MATLAB path.');

src = matfile(opts.manojDatasetFile);
assert(isequal(size(src,'X_train'),[nOriginal 306 151]) && ...
    numel(D.subject_id_train)==nOriginal && numel(D.base_train)==nOriginal && ...
    numel(D.event_uid_train)==nOriginal, 'Manoj training arrays are misaligned.');
valSize = size(src,'X_val');
testSize = size(src,'X_test');
clear src
assert(usejava('jvm'),'ClinicalPositive:Java','Java is required for extraction locking.');
checkpointDir = [char(opts.outFile) '.parts'];
if ~isfolder(checkpointDir)
    [ok,msg] = mkdir(checkpointDir);
    assert(ok,'ClinicalPositive:Checkpoint','Could not create checkpoint folder: %s',msg);
end
batchLock = lock_extraction(fullfile(checkpointDir,'.extraction.lock')); %#ok<NASGU>
assert(~isfile(opts.outFile) && ~isfolder(opts.outFile), ...
    'Output already exists. Choose a fresh path.');
assert(~isfile(legacyStage) && ~isfolder(legacyStage), ...
    'A legacy staging artifact appeared. Choose a fresh outFile.');

prep = D.preprocessSpec;
prep.channelLabels = D.chanLabels;
prep.badChannels = strings(0,1);
prep.excludedIntervalsSec = zeros(0,2);
[rawFiles,~,runIndex] = unique(string(C.raw_file),'stable');
rawPaths = cellstr(rawFiles);
rawStamps = stamp_files(rawPaths);
helperNames = {'SpikeScout_Prepare_Run_C','SpikeScout_Epochs_C','SpikeScout_NormalizationC', ...
    'SpikeScout_Notch60_C','ft_read_header','ft_preprocessing','ft_resampledata','ft_selectdata'};
helperPaths = [cellfun(@which,helperNames,'UniformOutput',false), {[mfilename('fullpath') '.m']}];
helperStamps = stamp_files(helperPaths);
recipe = struct('Version','clinical_positive_part_v1','Inputs',{inputPaths}, ...
    'InputStamps',{inputStamps},'Helpers',{helperPaths},'HelperStamps',{helperStamps}, ...
    'MATLAB',version,'Preparation',prep,'WindowSec',D.buildInfo.windowSec, ...
    'AppendToCombined',opts.appendToCombined,'ApprovalMode',approvalMode);
plan = struct('Recipe',recipe,'RawPaths',{rawPaths},'RawStamps',{rawStamps}, ...
    'RunIndex',runIndex,'EventUID',string(C.event_uid),'OnsetSec',C.onset_local_seconds);
assert(isequal(stamp_files(inputPaths),inputStamps),'ClinicalPositive:InputChanged', ...
    'A source dataset, pool or selection file changed while it was read.');
validate_checkpoint_plan(checkpointDir,plan);
fprintf('Recording checkpoints: %s\n',checkpointDir);

nReused = 0;
nKept = 0;
for k = 1:numel(rawPaths)
    rows = find(runIndex == k);
    partSpec = recording_spec(plan,k,rows);
    partFile = recording_part_path(checkpointDir,k);
    if isfile(partFile)
        part = read_recording_part(partFile,partSpec);
        nReused = nReused+1;
        fprintf('Reused clinical run %d/%d (%d kept of %d marks).\n', ...
            k,numel(rawPaths),nnz(part.Keep),numel(rows));
    else
        fprintf('Extracting clinical run %d/%d (%d marks).\n',k,numel(rawPaths),numel(rows));
        part = extract_recording_part(partSpec);
        save_checkpoint(partFile,struct('Spec',partSpec,'Part',part));
        fprintf('Checkpointed clinical run %d/%d (%d kept).\n', ...
            k,numel(rawPaths),nnz(part.Keep));
    end
    nKept = nKept+nnz(part.Keep);
    clear part
end
assert(nKept > 0,'No clinical epoch survived Experiment C extraction.');
assert(isequal(stamp_files(inputPaths),inputStamps) && ...
    isequal(stamp_files(rawPaths),rawStamps) && ...
    isequal(stamp_files(helperPaths),helperStamps) && ...
    isequal(cellfun(@which,helperNames,'UniformOutput',false),helperPaths(1:end-1)), ...
    'ClinicalPositive:InputChanged','An input or preprocessing helper changed during extraction.');

working = [tempname(checkpointDir) '.assembling.mat'];
assemblyCleanup = onCleanup(@()delete_if_exists(working)); %#ok<NASGU>
fprintf('Assembling %d kept clinical windows from %d recording checkpoints.\n', ...
    nKept,numel(rawPaths));
[ok,msg] = copyfile(opts.manojDatasetFile,working);
assert(ok,'Could not stage a dataset copy: %s',msg);
buildInfo = D.buildInfo;
buildInfo.complete = false;
save(working,'buildInfo','-append');
M = matfile(working,'Writable',true);
nAdded = 0;
for k = 1:numel(rawPaths)
    rows = find(runIndex == k);
    part = read_recording_part(recording_part_path(checkpointDir,k),recording_spec(plan,k,rows));
    C.Keep(rows) = part.Keep;
    C.Reason(rows) = part.Reason;
    C.ScaleMag(rows) = part.ScaleMag;
    C.ScaleGrad(rows) = part.ScaleGrad;
    kept = rows(part.Keep);
    if ~isempty(kept)
        dest = nOriginal+nAdded+(1:numel(kept));
        M.X_train(dest,1:306,1:151) = part.X;
        C.output_array_row(kept) = dest(:);
        nAdded = nAdded+numel(kept);
    end
    clear part
end
assert(nAdded == nKept,'ClinicalPositive:Checkpoint','Kept window count changed during assembly.');
assert(isequal(size(M,'X_train'),[nOriginal+nAdded 306 151]) && ...
    isequal(size(M,'X_val'),valSize) && isequal(size(M,'X_test'),testSize), ...
    'Unexpected output array dimensions.');
clear M

ClinicalEpochs = C;
if opts.appendToCombined
    ClinicalEpochs = [prior.ClinicalEpochs; C];
end
kept = sortrows(C(C.Keep,:),'output_array_row');
y_train = [double(D.y_train(:)); ones(nAdded,1)];
subject_id_train = [cellstr(string(D.subject_id_train(:))); cellstr(string(kept.subject))];
base_train = [cellstr(string(D.base_train(:))); cellstr(string(kept.run))];
event_uid_train = [string(D.event_uid_train(:)); string(kept.event_uid)];
training_source = [priorTrainingSource; repmat("clinical_report_positive",nAdded,1)];
trainSubj = unique(subject_id_train,'stable');
buildInfo = D.buildInfo;
if opts.appendToCombined
    addition = struct('sourceDatasetFile',char(opts.manojDatasetFile), ...
        'poolFile',char(opts.poolFile),'selectionFile',char(selectionFile), ...
        'approvalMode',approvalMode,'nClinicalTrainAdded',nAdded);
    if isfield(buildInfo.clinicalAddition,'appendHistory')
        history = buildInfo.clinicalAddition.appendHistory;
        buildInfo.clinicalAddition.appendHistory = [history(:); addition];
    else
        buildInfo.clinicalAddition.appendHistory = addition;
    end
    buildInfo.clinicalAddition.nClinicalTrain = nPriorClinical+nAdded;
else
    buildInfo.clinicalAddition = struct('sourceManojFile',char(opts.manojDatasetFile), ...
        'poolFile',char(opts.poolFile),'selectionFile',char(selectionFile),'approvalMode',approvalMode, ...
        'nClinicalTrain',nAdded,'subjectPolicy','new_patients_only', ...
        'note','Original EventPlan, RunRecords, and Tsummary describe the Manoj source.');
end
CombinedSummary = table(nOriginal-nPriorClinical,nPriorClinical+nAdded,numel(y_train),sum(y_train==1), ...
    sum(y_train==0),numel(D.y_val),numel(D.y_test), ...
    'VariableNames',{'NManojTrain','NClinicalTrain','NTrain','NTrainSpike', ...
    'NTrainNoSpike','NVal','NTest'});
save(working,'y_train','subject_id_train','base_train','event_uid_train', ...
    'training_source','trainSubj','buildInfo','ClinicalEpochs','CombinedSummary','-append');
assert(~isfile(opts.outFile) && ~isfolder(opts.outFile), ...
    'The final destination appeared during extraction.');
assert(isequal(stamp_files(inputPaths),inputStamps),'ClinicalPositive:InputChanged', ...
    'A source dataset, pool or selection file changed during assembly.');
publish_file(working,char(opts.outFile));
results.nAdded = nAdded;
results.checkpointDir = checkpointDir;
results.nReusedRuns = nReused;
results.nExtractedRuns = numel(rawPaths)-nReused;
disp(CombinedSummary)
fprintf('Saved combined dataset: %s\n',opts.outFile);
end

function validate_checkpoint_plan(folder,plan)
path = fullfile(folder,'plan.mat');
if isfile(path)
    saved = load(path,'plan');
    assert(isfield(saved,'plan') && isequaln(saved.plan,plan), ...
        'ClinicalPositive:Recipe', ...
        ['Recording checkpoints belong to a different extraction recipe: %s. ' ...
         'Use the original inputs and helpers or choose a fresh outFile.'],folder);
else
    assert(isempty(dir(fullfile(folder,'run_*.mat'))), ...
        'ClinicalPositive:Recipe','Recording parts exist without a checkpoint plan: %s',folder);
    save_checkpoint(path,struct('plan',plan));
end
end

function path = recording_part_path(folder,k)
path = fullfile(folder,sprintf('run_%05d.mat',k));
end

function spec = recording_spec(plan,k,rows)
fields = plan.Recipe;
spec = struct('Recipe',fields,'RawFile',plan.RawPaths{k},'RawStamp',plan.RawStamps{k}, ...
    'EventUID',plan.EventUID(rows),'OnsetSec',plan.OnsetSec(rows));
end

function part = extract_recording_part(spec)
R = SpikeScout_Prepare_Run_C(spec.RawFile,spec.Recipe.Preparation);
[X,A] = SpikeScout_Epochs_C(R,spec.OnsetSec,spec.Recipe.WindowSec);
if ~any(A.Keep), X = zeros(0,306,151,'single'); end
part = struct('Keep',A.Keep(:),'Reason',string(A.Reason(:)), ...
    'ScaleMag',R.normalization.scaleMag,'ScaleGrad',R.normalization.scaleGrad,'X',X);
check_recording_part(part,numel(spec.EventUID));
assert(isequal(file_stamp(spec.RawFile),spec.RawStamp),'ClinicalPositive:InputChanged', ...
    'A recording changed during extraction: %s',spec.RawFile);
end

function part = read_recording_part(path,spec)
saved = load(path,'Spec','Part');
assert(all(isfield(saved,{'Spec','Part'})) && isequaln(saved.Spec,spec), ...
    'ClinicalPositive:Checkpoint','Recording checkpoint does not match its planned inputs: %s',path);
part = saved.Part;
check_recording_part(part,numel(spec.EventUID));
end

function check_recording_part(part,n)
assert(isstruct(part) && isscalar(part) && ...
    all(isfield(part,{'Keep','Reason','ScaleMag','ScaleGrad','X'})) && ...
    islogical(part.Keep) && isequal(size(part.Keep),[n 1]) && ...
    isstring(part.Reason) && isequal(size(part.Reason),[n 1]) && ...
    isscalar(part.ScaleMag) && isscalar(part.ScaleGrad) && ...
    all(isfinite([part.ScaleMag part.ScaleGrad])) && ...
    isfloat(part.X) && isreal(part.X) && ...
    isequal(size(part.X),[nnz(part.Keep) 306 151]) && all(isfinite(part.X(:))), ...
    'ClinicalPositive:Checkpoint','Recording checkpoint has inconsistent windows or QC rows.');
end

function save_checkpoint(path,data)
stage = [tempname(fileparts(path)) '.tmp.mat'];
cleanup = onCleanup(@()delete_if_exists(stage)); %#ok<NASGU>
save(stage,'-struct','data','-v7.3');
publish_file(stage,path);
end

function publish_file(stage,path)
source = java.io.File(stage);
target = java.io.File(path);
javaMethod('move','java.nio.file.Files',source.toPath(),target.toPath(), ...
    javaArray('java.nio.file.CopyOption',0));
end

function cleanup = lock_extraction(path)
handle = java.io.RandomAccessFile(path,'rw');
try
    channel = handle.getChannel();
    lock = channel.tryLock();
    assert(~isempty(lock),'ClinicalPositive:InProgress', ...
        'Another MATLAB session is using this output.');
catch ME
    handle.close();
    rethrow(ME);
end
cleanup = onCleanup(@()release_extraction(handle,lock));
end

function release_extraction(handle,lock)
handleCleanup = onCleanup(@()handle.close()); %#ok<NASGU>
lock.release();
end

function stamps = stamp_files(paths)
stamps = cellfun(@file_stamp,paths,'UniformOutput',false);
end

function stamp = file_stamp(path)
assert(isfile(path),'ClinicalPositive:Source','Missing extraction input or helper: %s',path);
entry = dir(path);
assert(isscalar(entry) && ~entry.isdir,'ClinicalPositive:Source','Expected one file: %s',path);
stamp = [entry.bytes entry.datenum];
end

function delete_if_exists(path)
if isfile(path), delete(path); end
end

function prior = read_combined_source(datasetFile,D)
required = {'ClinicalEpochs','training_source','CombinedSummary','event_uid_val','event_uid_test'};
vars = who('-file',char(datasetFile));
assert(all(ismember(required,vars)) && ...
    ~any(ismember({'negative_source_train','ClinicalNoSpikeEpochs'},vars)) && ...
    ~any(isfield(D.buildInfo,{'backgroundAddition','clinicalNoSpikeAddition'})), ...
    'ClinicalAppend:Source', 'Expected an original combined Step13b dataset before negative additions.');
knownTrainVars = {'X_train','y_train','subject_id_train','base_train','event_uid_train'};
assert(all(ismember(vars(endsWith(vars,'_train')),knownTrainVars)), ...
    'ClinicalAppend:Source','The source contains unsupported additional training arrays.');
prior = load(datasetFile,required{:});
C = prior.ClinicalEpochs;
clinicalVars = {'event_uid','subject','subject_key','run','raw_file','onset_local_seconds', ...
    'candidate_for_training_after_qc','Keep','Reason','output_array_row','ScaleMag','ScaleGrad'};
assert(istable(C) && all(ismember(clinicalVars,C.Properties.VariableNames)) && ...
    islogical(C.Keep) && iscolumn(C.Keep), ...
    'ClinicalAppend:Schema','Unexpected existing ClinicalEpochs schema.');
src = matfile(datasetFile);
n = numel(D.y_train);
assert(isequal(size(src,'X_train'),[n 306 151]) && ...
    isequal(size(src,'X_val'),[numel(D.y_val) 306 151]) && ...
    isequal(size(src,'X_test'),[numel(D.y_test) 306 151]) && ...
    all([numel(D.subject_id_train) numel(D.base_train) numel(D.event_uid_train) ...
         numel(prior.training_source)] == n) && ...
    all(ismember(double(D.y_train(:)),[0 1])) && ...
    numel(prior.event_uid_val) == numel(D.y_val) && ...
    numel(prior.event_uid_test) == numel(D.y_test) && ...
    numel(D.subject_id_val) == numel(D.y_val) && ...
    numel(D.subject_id_test) == numel(D.y_test), ...
    'ClinicalAppend:Alignment','Existing train, validation or test arrays are misaligned.');

prior.training_source = string(prior.training_source(:));
manoj = prior.training_source == "manoj_reviewer";
clinical = prior.training_source == "clinical_report_positive";
prior.HeldOutUID = [string(prior.event_uid_val(:)); string(prior.event_uid_test(:))];
sourceUID = [string(D.event_uid_train(:)); prior.HeldOutUID];
clinicalUID = string(C.event_uid(:));
assert(nnz(manoj) > 0 && nnz(clinical) > 0 && all(manoj | clinical) && ...
    isequal(find(clinical),(nnz(manoj)+1:n)') && ...
    all(valid_id(sourceUID)) && numel(unique(sourceUID)) == numel(sourceUID) && ...
    all(valid_id(clinicalUID)) && numel(unique(clinicalUID)) == height(C), ...
    'ClinicalAppend:Provenance','Existing source or event IDs are inconsistent.');

kept = sortrows(C(C.Keep,:),'output_array_row');
manojIDs = subject_key([string(D.subject_id_train(manoj)); ...
    string(D.subject_id_val(:)); string(D.subject_id_test(:))]);
assert(isequal(double(kept.output_array_row),find(clinical)) && ...
    isequal(string(kept.event_uid),string(D.event_uid_train(clinical))) && ...
    isequal(string(kept.subject),string(D.subject_id_train(clinical))) && ...
    isequal(string(kept.run),string(D.base_train(clinical))) && ...
    isequal(string(C.subject_key),subject_key(C.subject)) && ...
    all(valid_id(manojIDs)) && ~any(ismember(string(C.subject_key),manojIDs)) && ...
    all(double(D.y_train(clinical)) == 1), ...
    'ClinicalAppend:Provenance','Existing ClinicalEpochs does not match its training rows.');

S = prior.CombinedSummary;
summaryNames = {'NManojTrain','NClinicalTrain','NTrain','NTrainSpike','NTrainNoSpike','NVal','NTest'};
summaryCounts = [nnz(manoj),nnz(clinical),n,nnz(D.y_train == 1),nnz(D.y_train == 0), ...
    numel(D.y_val),numel(D.y_test)];
metadata = D.buildInfo.clinicalAddition;
assert(isstruct(metadata) && isscalar(metadata) && ...
    all(isfield(metadata,{'sourceManojFile','nClinicalTrain','subjectPolicy'})) && ...
    isequal(metadata.nClinicalTrain,nnz(clinical)) && strcmp(metadata.subjectPolicy,'new_patients_only') && ...
    istable(S) && height(S) == 1 && isequal(S.Properties.VariableNames,summaryNames) && ...
    isequal(S{1,:},summaryCounts), ...
    'ClinicalAppend:Summary','Existing clinical build metadata or summary is inconsistent.');
if isfield(metadata,'appendHistory')
    assert(isstruct(metadata.appendHistory) && ...
        isequal(fieldnames(metadata.appendHistory), ...
        {'sourceDatasetFile';'poolFile';'selectionFile';'approvalMode';'nClinicalTrainAdded'}), ...
        'ClinicalAppend:Summary','Unexpected existing clinical append history schema.');
end
end

function C = align_clinical_columns(C,existing)
names = existing.Properties.VariableNames;
assert(isequal(sort(names),sort(C.Properties.VariableNames)), ...
    'ClinicalAppend:Schema','The new pool and existing ClinicalEpochs have different columns.');
C = C(:,names);
for k = 1:numel(names)
    name = names{k};
    assert(strcmp(class(C.(name)),class(existing.(name))) && ...
        size(C.(name),2) == size(existing.(name),2), ...
        'ClinicalAppend:Schema','ClinicalEpochs column %s has an incompatible type or width.',name);
end
end

function flag = yes(x)
flag = ismember(lower(strtrim(string(x))),["yes","true","1"]);
end

function key = subject_key(x)
key = lower(strtrim(string(x)));
key = regexprep(key,'_run_?\d+.*$','');
key = regexprep(key,'[^a-z0-9]','');
end

function flag = valid_id(x)
flag = ~ismissing(x) & strlength(x)>0;
end