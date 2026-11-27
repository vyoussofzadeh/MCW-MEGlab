function P = Step0d_Plan_Clinical_NoSpike_Review_C(options)
% Build a clinical no-spike REVIEW queue, with no automatic labels.
% Use the completed Step13b combined dataset to recover the exact kept
% clinical training FIFs. Use all_clinical_marks.csv from the same Step0b
% pool. Classic detector candidates and independently sampled background go
% in one queue. A CNN can also contribute candidate windows.
%
% Required: datasetFile, outDir (new review outputs are saved below it).
% Optional: allClinicalMarksFile (inferred from original pool if available),
% maxRuns (default all), backgroundPerRun (8), classicPerRun (8),
% cnnModelFile (empty), cnnPerRun (8), seed (20261126).
% Set classicPerRun=0 to plan background without running the classic detector.
% Each row has raw-start seconds. Inspect the full ReviewFromSec to
% ReviewToSec span and enter no_spike, spike, or unsure and your Reviewer ID.
% Use the reviewed CSV with Step13q_Add_Reviewed_Clinical_NoSpike_C.

o = struct('datasetFile','','outDir','','allClinicalMarksFile','', ...
    'maxRuns',Inf,'backgroundPerRun',8,'classicPerRun',8,'cnnModelFile','', ...
    'cnnPerRun',8,'seed',20261126);
assert(isstruct(options) && isscalar(options),'Supply an options struct.');
names = fieldnames(options);
for k = 1:numel(names)
    assert(isfield(o,names{k}),'Unknown review planning option: %s',names{k});
    o.(names{k}) = options.(names{k});
end
for name = {'backgroundPerRun','classicPerRun','cnnPerRun'}
    validateattributes(o.(name{1}),{'numeric'},{'scalar','real','finite','integer','nonnegative'});
end
if ~isequal(o.maxRuns,Inf)
    validateattributes(o.maxRuns,{'numeric'},{'scalar','real','finite','integer','positive'});
end
validateattributes(o.seed,{'numeric'},{'scalar','real','integer','>=',0,'<=',2^32-1});
assert(isfile(o.datasetFile),'Supply the completed Step13b combined datasetFile.');
assert(strlength(string(o.outDir))>0,'Supply a review output folder.');
assert(exist('ft_read_header','file')==2,'Add FieldTrip to the MATLAB path.');

D = load(char(o.datasetFile),'ClinicalEpochs','buildInfo','preprocessSpec', ...
    'subject_id_train','subject_id_val','subject_id_test');
assert(all(isfield(D,{'ClinicalEpochs','buildInfo','preprocessSpec', ...
    'subject_id_train','subject_id_val','subject_id_test'})) && ...
    D.buildInfo.complete && isequal(D.buildInfo.windowSec,[-0.25 0.5]) && ...
    isequal(D.preprocessSpec.bpFreq,[1 70]) && ...
    strcmp(D.preprocessSpec.lineNoiseMethod,'notch'), ...
    'Use the completed 1–70 Hz notch Manoj + Clinical dataset.');
C = D.ClinicalEpochs;
assert(istable(C) && all(ismember({'Keep','raw_file','subject_key','onset_local_seconds'}, ...
    C.Properties.VariableNames)), 'The dataset has no usable kept clinical provenance.');
C = C(logical(C.Keep),:);
raw = strtrim(string(C.raw_file(:)));
patient = patient_key(C.subject_key);
assert(all(~ismissing(raw) & strlength(raw)>0) && all(~ismissing(patient) & strlength(patient)>0), ...
    'A clinical epoch lacks its FIF or patient ID.');
runs = unique(table(patient,raw,'VariableNames',{'PatientID','RawFile'}),'stable');
assert(height(runs)>0 && numel(unique(runs.RawFile))==height(runs), ...
    'Clinical FIFs must have one patient owner each.');
assert(all(ismember(runs.PatientID,patient_key(D.subject_id_train))) && ...
    ~any(ismember(runs.PatientID,patient_key([D.subject_id_val(:); D.subject_id_test(:)]))), ...
    'Review planning requires the clinical training patients from the source dataset.');

marksFile = char(o.allClinicalMarksFile);
if isempty(marksFile) && isfield(D.buildInfo,'clinicalAddition') && ...
        isfield(D.buildInfo.clinicalAddition,'poolFile')
    marksFile = fullfile(fileparts(D.buildInfo.clinicalAddition.poolFile),'all_clinical_marks.csv');
end
assert(isfile(marksFile), ...
    'Supply options.allClinicalMarksFile from the matching Step0b pool. Looked for %s.',marksFile);
A = readtable(marksFile,'TextType','string');
assert(all(ismember({'raw_file','onset_local_seconds'},A.Properties.VariableNames)), ...
    'Use the original all_clinical_marks.csv with raw_file and onset_local_seconds.');
sourcePaths = strtrim(string(A.raw_file(:)));
allOnsets = str2double(string(A.onset_local_seconds(:)));
savedOnsets = str2double(string(C.onset_local_seconds(:)));
runs.Available = isfile(runs.RawFile);
runs.HasMarkInventory = ismember(runs.RawFile,sourcePaths);
eligible = find(runs.Available & runs.HasMarkInventory);
assert(~isempty(eligible),'No clinical training FIFs with a matching mark inventory are accessible.');
take = eligible(1:min(numel(eligible),o.maxRuns));
fprintf('\nClinical review inventory: %d eligible of %d recordings. Planning %d.\n', ...
    numel(eligible),height(runs),numel(take));
if numel(eligible)<height(runs)
    disp(runs(~(runs.Available & runs.HasMarkInventory),:));
end

classicRunner = '';
if o.classicPerRun>0
    classicRunner = 'Run_Classic_Spike_Detector_On_One_Raw';
    if exist(classicRunner,'file')~=2
        classicRunner = 'Step6_Run_Classic_Spike_Detector_On_One_Raw';
    end
    assert(exist(classicRunner,'file')==2, ...
        'Add the SpikeScout classic detector folder, or set classicPerRun=0 for a background-only pilot.');
end
useCNN = strlength(string(o.cnnModelFile))>0 && o.cnnPerRun>0;
if useCNN
    assert(isfile(o.cnnModelFile) && exist('Run_Model_On_One_Raw','file')==2, ...
        'Add the SpikeScout DL runner and supply an accessible CNN model file.');
end

if ~isfolder(o.outDir), mkdir(o.outDir); end
outDir = tempname(char(o.outDir));
mkdir(outDir);
stream = RandStream('mt19937ar','Seed',double(o.seed));
blocks = cell(numel(take),1);
runs.Planned = false(height(runs),1);
runs.ClassicCandidateMat = strings(height(runs),1);
runs.CNNCandidateMat = strings(height(runs),1);
runs.BackgroundWindows = zeros(height(runs),1);
runs.ClassicWindows = zeros(height(runs),1);
runs.CNNWindows = zeros(height(runs),1);
edge = 5;
if isfield(D.preprocessSpec,'edgeGuardSec'), edge = double(D.preprocessSpec.edgeGuardSec); end
for k = 1:numel(take)
    j = take(k);
    rawFile = char(runs.RawFile(j));
    fprintf('\nClinical review run %d/%d\n%s\n',k,numel(take),rawFile);
    known = [allOnsets(sourcePaths==runs.RawFile(j)); savedOnsets(raw==runs.RawFile(j))];
    assert(all(isfinite(known) & known>=0),'Known marks in this FIF need verified recording-local times.');
    known = unique(known);
    h = ft_read_header(rawFile);
    assert(h.nTrials==1 && isfinite(h.Fs) && h.Fs>0, 'Expected a continuous FIF.');
    lastSec = (double(h.nSamples)-1)/double(h.Fs);
    lo = ceil((edge+0.25)*200);
    hi = floor((lastSec-edge-0.50)*200);

    % This sample is independent of both detector outputs.
    ordinary = ((lo+randi(stream,400)-1):400:hi)'/200;
    ordinary = ordinary(~contains_mark(ordinary,known,1));
    order = randperm(stream,numel(ordinary),min(o.backgroundPerRun,numel(ordinary)));
    ordinary = sort(ordinary(order));
    T = make_rows(runs(j,:),ordinary,NaN(size(ordinary)), ...
        "ordinary_background","",j);
    runs.BackgroundWindows(j) = height(T);
    if ~isempty(classicRunner)
        folder = fullfile(outDir,sprintf('run_%03d_classic',j));
        mkdir(folder);
        in = struct('detectorMode','classic','rawFile',rawFile,'modelFile','', ...
            'outDir',folder,'step6OutDir',folder,'spikeTemplateFile','', ...
            'useSpikeWaveTemplate',false,'useBandpass',true,'bpFreq',[1 70], ...
            'classicZThresh',5,'classicMinIntervalSec',0.20, ...
            'classicSpikeBand',[1 70],'classicStatsWinSec',2, ...
            'classicStatsWinType','global','probThreshold',5, ...
            'minSeparationSec',0.20,'scanStrideSec',NaN,'miniBatchSize',1, ...
            'tStartSec',NaN,'tEndSec',NaN,'refineToGfpPeak',false, ...
            'refineWinSec',0.15,'useRefinedTimeForEvent',false,'refineMetric','global_gfp');
        scan = candidate_mat(feval(classicRunner,rawFile,'',folder,in),folder);
        runs.ClassicCandidateMat(j) = scan;
        K = detector_rows(scan,runs(j,:),known,T.CenterSec,lo,hi,o.classicPerRun,"classic_candidate",j);
        runs.ClassicWindows(j) = height(K);
        T = [T;K];
    end
    if useCNN
        folder = fullfile(outDir,sprintf('run_%03d_cnn',j));
        mkdir(folder);
        in = struct('detectorMode','dl','probThreshold',0.60, ...
            'scanStrideSec',0.025,'minSeparationSec',0.15);
        scan = candidate_mat(Run_Model_On_One_Raw(rawFile,char(o.cnnModelFile),folder,in),folder);
        runs.CNNCandidateMat(j) = scan;
        K = detector_rows(scan,runs(j,:),known,T.CenterSec,lo,hi,o.cnnPerRun,"cnn_candidate",j);
        runs.CNNWindows(j) = height(K);
        T = [T;K];
    end
    blocks{k} = sortrows(T,'CenterSec');
    runs.Planned(j) = true;
    fprintf('Queued %d background, %d classic and %d CNN windows.\n', ...
        runs.BackgroundWindows(j),runs.ClassicWindows(j),runs.CNNWindows(j));
end
Q = vertcat(blocks{:});
reviewFile = fullfile(outDir,'clinical_no_spike_review_queue.csv');
writetable(Q,reviewFile);
writetable(runs,fullfile(outDir,'clinical_no_spike_runs.csv'));
P = struct('OutDir',outDir,'ReviewFile',reviewFile,'Queue',Q,'Runs',runs, ...
    'DatasetFile',char(o.datasetFile),'AllClinicalMarksFile',marksFile,'Options',o);
save(fullfile(outDir,'clinical_no_spike_plan.mat'),'P','-v7.3');
fprintf('\nReview queue: %d unlabeled windows\n%s\n',height(Q),reviewFile);
end

function rows = detector_rows(path,run,known,used,lo,hi,maxRows,source,index)
available = who('-file',char(path));
fields = intersect({'Tfull','rawFile','opts','opts6','FsModel'},available,'stable');
S = load(char(path),fields{:});
assert(isfield(S,'Tfull') && istable(S.Tfull), 'Expected a candidate Tfull table: %s',char(path));
if isfield(S,'rawFile')
    actualRaw = string(S.rawFile);
elseif isfield(S,'opts') && isfield(S.opts,'rawFile')
    actualRaw = string(S.opts.rawFile);
elseif isfield(S,'opts6') && isfield(S.opts6,'rawFile')
    actualRaw = string(S.opts6.rawFile);
else
    error('Candidate MAT has no recorded raw path: %s',char(path));
end
assert(actualRaw==run.RawFile,'Candidate MAT corresponds to a different FIF: %s',char(path));
T = S.Tfull;
if isempty(T)
    rows = make_rows(run,zeros(0,1),zeros(0,1),source,path,index);
    return;
end
names = T.Properties.VariableNames;
if ismember('modelCenterTimeSec',names)
    center = double(T.modelCenterTimeSec(:));
elseif ismember('eventTimeLocalSec',names)
    center = double(T.eventTimeLocalSec(:));
elseif ismember('modelCenterSampleLocal',names) && isfield(S,'FsModel') && S.FsModel>0
    center = (double(T.modelCenterSampleLocal(:))-1)/double(S.FsModel);
elseif ismember('eventSampleLocal',names) && isfield(S,'FsModel') && S.FsModel>0
    center = (double(T.eventSampleLocal(:))-1)/double(S.FsModel);
else
    error('No recording-local candidate times in %s.',char(path));
end
score = nan(height(T),1);
for field = {'probSpike','classicZ','classicScore'}
    if ismember(field{1},names)
        score = double(T.(field{1})(:));
        break;
    end
end
center = round(center*200)/200;
valid = isfinite(center) & center>=lo/200 & center<=hi/200 & ~contains_mark(center,known,0.15);
indices = find(valid);
rank = score(indices);
rank(~isfinite(rank)) = -Inf;
[~,order] = sort(rank,'descend');
chosen = zeros(min(maxRows,numel(indices)),1);
n = 0;
for j = indices(order).'
    if any(abs(center(j)-[used;center(chosen(1:n))])<0.5), continue; end
    n = n+1;
    chosen(n) = j;
    if n==maxRows, break; end
end
chosen = chosen(1:n);
rows = make_rows(run,center(chosen),score(chosen),source,path,index);
end

function blocked = contains_mark(centers,marks,guardSec)
sample = round(centers(:)*200);
ref = round(marks(:).'*200);
guard = round(guardSec*200);
blocked = any(ref>=sample-50-guard & ref<=sample+100+guard,2);
end

function T = make_rows(run,centers,scores,source,scan,index)
n = numel(centers);
id = "clinical_review_" + string(index) + "_" + string(round(centers*200));
T = table(id,repmat(run.PatientID,n,1),repmat(run.RawFile,n,1), ...
    centers,centers-0.25,centers+0.5,repmat(source,n,1),repmat(string(scan),n,1), ...
    scores,strings(n,1),strings(n,1), 'VariableNames', ...
    {'ReviewID','PatientID','RawFile','CenterSec','ReviewFromSec','ReviewToSec', ...
    'Source','CandidateMat','DetectorScore','ReviewLabel','Reviewer'});
end

function path = candidate_mat(value,folder)
if ischar(value) || (isstring(value) && isscalar(value))
    path = string(value);
    if isfile(path), return; end
elseif isstruct(value) && isscalar(value)
    for field = {'outMat','step6Mat','step6MatFile','candidateMat','fullMat'}
        if isfield(value,field{1})
            path = string(value.(field{1}));
            if isscalar(path) && isfile(path), return; end
        end
    end
end
d = dir(fullfile(folder,'*candidates*refined_full.mat'));
if isempty(d), d = dir(fullfile(folder,'*candidates*.mat')); end
assert(isscalar(d),'Could not identify the detector candidate MAT in %s.',folder);
path = string(fullfile(d.folder,d.name));
end

function key = patient_key(value)
key = regexprep(lower(strtrim(string(value(:)))),'_run_?\d+.*$','');
key = regexprep(key,'[^a-z0-9]','');
end
