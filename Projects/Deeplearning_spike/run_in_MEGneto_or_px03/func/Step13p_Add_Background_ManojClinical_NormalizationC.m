function results = Step13p_Add_Background_ManojClinical_NormalizationC(opts)
% Add sampled unreviewed background to the completed Manoj + Clinical C dataset.
% Required: datasetFile, allClinicalMarksFile, outFile.
% Options: backgroundFraction=.30 (fraction of all training negatives),
% guardSec=1 (gap between the entire background epoch and each known mark),
% spacingSec=2, seed=20261104, dryRun=true.
% Labels are sampled-background assumptions, not reviewer-confirmed negatives.

assert(all(isfield(opts,{'datasetFile','allClinicalMarksFile','outFile'})), ...
    'Supply datasetFile, allClinicalMarksFile and outFile.');
defaults = struct('backgroundFraction',0.30,'guardSec',1, ...
    'spacingSec',2,'seed',20261104,'dryRun',true);
names = fieldnames(defaults);
for k = 1:numel(names)
    if ~isfield(opts,names{k}), opts.(names{k})=defaults.(names{k}); end
end
assert(opts.backgroundFraction>0 && opts.backgroundFraction<1 && ...
    opts.guardSec>=0 && opts.spacingSec>=0.75, 'Invalid sampling options.');
assert(isfile(opts.datasetFile) && isfile(opts.allClinicalMarksFile), ...
    'An input file is missing.');
D = load(opts.datasetFile,'buildInfo','preprocessSpec','normalizationC','chanLabels', ...
    'EventPlan','ClinicalEpochs','RunRecords','CombinedSummary','training_source', ...
    'y_train','subject_id_train','subject_id_val','subject_id_test','base_train','event_uid_train');
assert(D.buildInfo.complete && strcmp(D.normalizationC.version,'run_type_robust_v1') && ...
    isequal(D.preprocessSpec.bpFreq,[1 70]) && ...
    strcmp(D.preprocessSpec.lineNoiseMethod,'notch'), ...
    'Use the completed 1–70 Hz notch Manoj + Clinical dataset.');
assert(~isfield(D.buildInfo,'backgroundAddition'), ...
    'This reference already includes a background addition. Start from the original combined file.');
assert(exist('ft_read_header','file')==2 && exist('SpikeScout_Prepare_Run_C','file')==2 && ...
    exist('SpikeScout_Epochs_C','file')==2, 'Initialize FieldTrip 2022 and the C helpers first.');
ftRoot = '/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022';
assert(startsWith(which('ft_read_header'),[ftRoot filesep]) && ...
    startsWith(which('fiff_find_evoked'),[ftRoot filesep]), ...
    'Resolve the FieldTrip/MNE MATLAB path to the 2022 installation first.');

P = D.EventPlan;
C = D.ClinicalEpochs;
old = P(P.Keep & string(P.Split)=="train",:);
new = C(C.Keep,:);
runs = unique([table(string(old.RawFile),string(old.Subject),string(old.Base), ...
    'VariableNames',{'RawFile','Subject','Base'}); ...
    table(string(new.raw_file),string(new.subject),string(new.run), ...
        'VariableNames',{'RawFile','Subject','Base'})], ...
    'stable');
assert(height(unique(runs(:,'RawFile')))==height(runs), ...
    'A recording has inconsistent subject IDs.');
trainIDs = subject_key(D.subject_id_train);
heldOutIDs = subject_key([D.subject_id_val(:);D.subject_id_test(:)]);
runIDs = subject_key(runs.Subject);
assert(all(strlength(runIDs)>0 & ~ismissing(runIDs)) && ...
    all(ismember(runIDs,trainIDs)) && ~any(ismember(runIDs,heldOutIDs)), ...
    'Background recordings must belong only to current training subjects.');
assert(all(isfile(runs.RawFile)), 'A training recording is unavailable on this host.');

A = readtable(opts.allClinicalMarksFile,'TextType','string');
assert(all(ismember({'raw_file','onset_local_seconds'},A.Properties.VariableNames)), ...
    'Use all_clinical_marks.csv from the same Step0b pool.');
allClinicalOnsets = str2double(string(A.onset_local_seconds));
assert(all(ismember(string(new.raw_file),string(A.raw_file))), ...
    'The clinical mark inventory does not cover every clinical training recording.');
nOriginal = numel(D.y_train);
nNegative = nnz(D.y_train==0);
target = round(nNegative*opts.backgroundFraction/(1-opts.backgroundFraction));
assert(numel(D.subject_id_train)==nOriginal && numel(D.training_source)==nOriginal && ...
    numel(D.event_uid_train)==nOriginal, 'Training metadata lengths disagree.');
rngState = rng;
restoreRng = onCleanup(@() rng(rngState));
rng(opts.seed,'twister');
pieces = cell(height(runs),1);
runRecordPaths = string(cellfun(@(r) r.rawFile,D.RunRecords,'UniformOutput',false));
assert(numel(unique(runRecordPaths))==numel(runRecordPaths), ...
    'Duplicate original run-QC records.');

for k = 1:height(runs)
    raw = runs.RawFile(k);
    h = ft_read_header(char(raw));
    duration = (double(h.nSamples)*double(h.nTrials)-1)/double(h.Fs);
    prep = run_options(D,k,runs,runRecordPaths);
    edge = prep.edgeGuardSec;
    start = edge+0.25;
    stop = duration-edge-0.50;
    onset = (start+rand*opts.spacingSec:opts.spacingSec:stop)';
    onset = round(onset*200)/200;

    excluded = double(prep.excludedIntervalsSec);
    for j = 1:size(excluded,1)
        onset(onset+0.50>=excluded(j,1) & onset-0.25<=excluded(j,2))=[];
    end
    known = [double(P.OnsetSec(string(P.RawFile)==raw)); ...
        allClinicalOnsets(string(A.raw_file)==raw); ...
        double(C.onset_local_seconds(string(C.raw_file)==raw))];
    assert(all(isfinite(known)), ...
        'Known marks have invalid times. Resolve timing before sampling this run.');
    for j = 1:numel(known)
        % Keep a guard interval between every saved background window and mark.
        onset(onset+0.50>=known(j)-opts.guardSec & ...
            onset-0.25<=known(j)+opts.guardSec)=[];
    end
    pieces{k}=table(repmat(k,numel(onset),1), ...
        repmat(raw,numel(onset),1),repmat(runs.Subject(k),numel(onset),1), ...
        repmat(runs.Base(k),numel(onset),1),onset, ...
        'VariableNames',{'RunIndex','RawFile','Subject','Base','OnsetSec'});
end
pool = vertcat(pieces{:});
assert(height(pool)>0,'No background windows remain after timing exclusions.');

% Draw one window per subject in turns, using a random order within each subject.
pool.SubjectKey = subject_key(pool.Subject);
subjects = unique(pool.SubjectKey,'stable');
subjects = subjects(randperm(numel(subjects)));
buckets = cell(numel(subjects),1);
for k = 1:numel(subjects)
    ix = find(pool.SubjectKey==subjects(k));
    buckets{k} = ix(randperm(numel(ix)));
end
take = min(target,height(pool));
selected = zeros(take,1);
position = ones(numel(subjects),1);
n = 0;
while n<take
    for k = 1:numel(subjects)
        if position(k)<=numel(buckets{k}) && n<take
            n=n+1;
            selected(n)=buckets{k}(position(k));
            position(k)=position(k)+1;
        end
    end
end
B = pool(selected,:);
B.EventUID = "sampled_background_"+string(opts.seed)+"_"+ ...
    string(B.RunIndex)+"_"+string(round(B.OnsetSec*200));
assert(numel(unique(B.EventUID))==height(B) && ...
    ~any(ismember(B.EventUID,string(D.event_uid_train))), 'Duplicate background IDs.');
B.Label = zeros(height(B),1);
B.ReviewStatus = repmat("sampled_unreviewed",height(B),1);
B.Keep = false(height(B),1);
B.Reason = strings(height(B),1);
B.output_array_row = nan(height(B),1);
B.ScaleMag = nan(height(B),1);
B.ScaleGrad = nan(height(B),1);
results = struct('outFile',char(opts.outFile),'nOriginalTrain',nOriginal, ...
    'nTargetBackground',target,'nPlannedBackground',height(B),'nAdded',0, ...
    'nSubjects',numel(unique(B.SubjectKey)),'dryRun',opts.dryRun);
fprintf('Original training: %d | spikes %d | rejected candidates %d.\n', ...
    nOriginal,nnz(D.y_train==1),nNegative);
fprintf('Background target %d | planned %d from %d training subjects.\n', ...
    target,height(B),results.nSubjects);
if opts.dryRun
    fprintf('Dry run only. No dataset was written.\n');
    return
end

working = [char(opts.outFile) '.building.mat'];
assert(~isfile(opts.outFile) && ~isfile(working), 'Choose a fresh output path.');
[ok,msg] = copyfile(opts.datasetFile,working);
assert(ok,'Could not stage dataset copy: %s',msg);
buildInfo = D.buildInfo;
buildInfo.complete = false;
save(working,'buildInfo','-append');
M = matfile(working,'Writable',true);
nAdded = 0;
usedRuns = unique(B.RunIndex,'stable');
for k = 1:numel(usedRuns)
    r = usedRuns(k);
    rows = find(B.RunIndex==r);
    prep = run_options(D,r,runs,runRecordPaths);
    fprintf('Background extraction %d/%d | %d windows.\n',k,numel(usedRuns),numel(rows));
    prepared = SpikeScout_Prepare_Run_C(char(runs.RawFile(r)),prep);
    assert(isequal(prepared.options.bpFreq,D.preprocessSpec.bpFreq) && ...
        strcmp(prepared.options.lineNoiseMethod,D.preprocessSpec.lineNoiseMethod) && ...
        prepared.options.lineFrequency==D.preprocessSpec.lineFrequency && ...
        prepared.options.Fs==200, 'Run preprocessing differs from the source dataset.');
    [X,E] = SpikeScout_Epochs_C(prepared,B.OnsetSec(rows),[-0.25 0.50]);
    B.Keep(rows) = E.Keep;
    B.Reason(rows) = string(E.Reason);
    B.ScaleMag(rows) = prepared.normalization.scaleMag;
    B.ScaleGrad(rows) = prepared.normalization.scaleGrad;
    kept = rows(E.Keep);
    if ~isempty(kept)
        dest = nOriginal+nAdded+(1:numel(kept));
        M.X_train(dest,1:306,1:151) = X;
        B.output_array_row(kept) = dest(:);
        nAdded = nAdded+numel(kept);
    end
    clear prepared X
end
assert(nAdded>0,'No background epochs survived extraction.');
assert(isequal(size(M,'X_train'),[nOriginal+nAdded,306,151]), ...
    'Unexpected final training dimensions.');
clear M
BackgroundEpochs = B;
kept = sortrows(B(B.Keep,:),'output_array_row');
y_train = [double(D.y_train(:));zeros(nAdded,1)];
subject_id_train = [cellstr(string(D.subject_id_train(:)));cellstr(kept.Subject)];
base_train = [cellstr(string(D.base_train(:)));cellstr(kept.Base)];
event_uid_train = [string(D.event_uid_train(:));kept.EventUID];
training_source = [string(D.training_source(:));repmat("sampled_background",nAdded,1)];
negative_source_train = repmat("positive",numel(y_train),1);
negative_source_train(1:nOriginal) = replace_labels(double(D.y_train(:)));
negative_source_train(nOriginal+1:end) = "sampled_background";
CombinedSummary = D.CombinedSummary;
CombinedSummary.NBackgroundTrain = nAdded;
CombinedSummary.NTrain = numel(y_train);
CombinedSummary.NTrainSpike = nnz(y_train==1);
CombinedSummary.NTrainNoSpike = nnz(y_train==0);
buildInfo.complete = true;
buildInfo.backgroundAddition = struct('sourceDataset',char(opts.datasetFile), ...
    'allClinicalMarksFile',char(opts.allClinicalMarksFile),'guardSec',opts.guardSec, ...
    'spacingSec',opts.spacingSec,'seed',opts.seed,'nAdded',nAdded, ...
    'labelDefinition','sampled_unreviewed_background; known-mark exclusion is not expert review');
save(working,'BackgroundEpochs','y_train','subject_id_train','base_train', ...
    'event_uid_train','training_source','negative_source_train','CombinedSummary','buildInfo','-append');
assert(~isfile(opts.outFile),'The final destination appeared during extraction.');
[ok,msg] = movefile(working,opts.outFile);
assert(ok,'Could not finalize dataset: %s',msg);
writetable(BackgroundEpochs,[char(opts.outFile) '.background_audit.csv']);
results.nAdded = nAdded;
disp(CombinedSummary)
fprintf('Saved combined dataset with sampled background: %s\n',opts.outFile);
end

function prep = run_options(D,index,runs,recordPaths)
prep = D.preprocessSpec;
hit = find(recordPaths==runs.RawFile(index));
if ~isempty(hit)
    prep = D.RunRecords{hit}.options;
end
prep.channelLabels = D.chanLabels;
end

function key = subject_key(x)
key = regexprep(lower(strtrim(string(x))),'_run_?\d+.*$','');
key = regexprep(key,'[^a-z0-9]','');
end

function source = replace_labels(y)
source = repmat("manoj_rejected_candidate",numel(y),1);
source(y==1) = "positive";
end