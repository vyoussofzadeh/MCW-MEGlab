function R = Step0d_Run_Clinical_MR3_Review(opts)
% Generate MR3 clinical candidate EVE files on the scanned FIF's sample clock.
% Required: outDir and exactly one of auditFile, datasetFile, or fifFiles.
% auditFile reads exact accessible RawFile rows with RawFound=true. Exact
% duplicate paths collapse; distinct audit processing variants are retained
% and identified by RunKey/ProcessingVariant.
% FIFs are read at their recorded sampling rate. The native EVE uses the
% original absolute sample clock; open it with the corresponding DetectorFIF.
% The legacy *_spk_DS.eve suffix is retained for mbrowse/review discovery.
% Optional: maxRuns (default all eligible), ftRoot, detectorDir, and an
% explicit detectorMap table/CSV (RawFile,DetectorFIF) for existing 200-Hz
% copies with matching clock/MEG channels. Omit it for native FIFs.
% An audit batch resumes completed candidate files under outDir/events.
% Each call writes its own inventory and blank review CSV under outDir.

o = struct('auditFile','','datasetFile','','fifFiles',strings(0,1), ...
    'outDir','','maxRuns',Inf,'detectorMap',table(), ...
    'ftRoot','/opt/matlab_toolboxes/ft_packages/Stable_version/fieldtrip-master', ...
    'detectorDir','/data/MEG/Research/SpikeDetection/Scripts/manoj');
assert(isstruct(opts) && isscalar(opts),'Supply an options struct.');
fields = fieldnames(opts);
for k = 1:numel(fields)
    assert(isfield(o,fields{k}),'Unknown option: %s',fields{k});
    o.(fields{k}) = opts.(fields{k});
end
if ~isequal(o.maxRuns,Inf)
    validateattributes(o.maxRuns,{'numeric'},{'scalar','real','finite','integer','positive'});
end
assert(strlength(string(o.outDir))>0,'Supply a clinical-only output folder.');
if exist('ft_freqanalysis','file')~=2 && isfolder(o.ftRoot)
    addpath(o.ftRoot);
    ft_defaults;
end
headerReader = which('ft_read_header');
assert(~isempty(headerReader) && exist('ft_preprocessing','file')==2, ...
    'Add the original FieldTrip installation to the MATLAB path.');
% Keep the low-level FIF readers together with the active FieldTrip version.
mneDir = fullfile(fileparts(fileparts(headerReader)),'external','mne');
if isfile(fullfile(mneDir,'fiff_setup_read_raw.m'))
    addpath(mneDir,'-begin');
end

fromAudit = strlength(string(o.auditFile))>0;
T = input_runs(o);
T.DetectorFIF = T.RawFile;
detectorMap = o.detectorMap;
if ~istable(detectorMap)
    detectorMap = readtable(detectorMap,'TextType','string');
end
if ~isempty(detectorMap)
    assert(all(ismember({'RawFile','DetectorFIF'},detectorMap.Properties.VariableNames)), ...
        'The map needs RawFile and DetectorFIF.');
    mapSource = strtrim(string(detectorMap.RawFile));
    mapTarget = strtrim(string(detectorMap.DetectorFIF));
    assert(all(ismember(mapSource,T.RawFile)) && numel(unique(mapSource))==height(detectorMap) && ...
        all(isfile(mapTarget)), ...
        'Map each original clinical FIF once to an accessible 200-Hz copy.');
    [hasMap,target] = ismember(T.RawFile,mapSource);
    T.DetectorFIF(hasMap) = mapTarget(target(hasMap));
end
assert(numel(unique(T.DetectorFIF))==height(T), ...
    'Each detector FIF must represent exactly one original clinical recording.');

if ~isfolder(o.outDir), mkdir(o.outDir); end
[ok,root] = fileattrib(char(o.outDir));
assert(ok && isscalar(root) && root.directory,'Cannot resolve the output folder.');
folder = tempname(root.Name);
mkdir(folder);
eventDir = folder;
if fromAudit, eventDir = fullfile(root.Name,'events'); end
if ~isfolder(eventDir), mkdir(eventDir); end
R = struct('OutDir',folder,'EventDir',eventDir,'ReviewFile','','Runs',table(),'Queue',table());

T.SourceHz = nan(height(T),1);
T.DetectorHz = nan(height(T),1);
T.FirstSample = nan(height(T),1);
T.FIFReader = strings(height(T),1);
T.CandidateEve = strings(height(T),1);
T.Candidates = zeros(height(T),1);
T.Reviewable = zeros(height(T),1);
T.Error = strings(height(T),1);
T.Status = repmat("unavailable_source_FIF",height(T),1);
for k = 1:height(T)
    if ~isfile(T.RawFile(k))
        T.Error(k) = "Source FIF is unavailable on this host.";
        continue;
    end
    try
        [sourceHdr,reader] = read_continuous_header(char(T.RawFile(k)));
        T.SourceHz(k) = sourceHdr.Fs;
        if T.DetectorFIF(k)==T.RawFile(k)
            h = sourceHdr;
        else
            [h,reader] = read_continuous_header(char(T.DetectorFIF(k)));
            verify_downsampled_pair(sourceHdr,h,T.RawFile(k));
        end
        validate_header(h);
        T.DetectorHz(k) = h.Fs;
        T.FirstSample(k) = first_sample(h);
        T.FIFReader(k) = reader;
        T.Status(k) = "ready";
    catch ME
        T.Status(k) = "header_failed";
        T.Error(k) = string(ME.message);
    end
end

inventoryFile = fullfile(folder,'clinical_mr3_runs.csv');
writetable(T,inventoryFile);
ready = find(T.Status=="ready");
fprintf('\nClinical FIFs ready: %d/%d. Inventory: %s\nEvent output: %s\n', ...
    numel(ready),height(T),inventoryFile,eventDir);
R.Runs = T;
for status = unique(T.Status(T.Status~="ready")).'
    failed = find(T.Status==status);
    first = failed(1);
    fprintf('Preflight %s: %d | %s\n  %s\n',char(status),numel(failed), ...
        char(T.Error(first)),char(T.DetectorFIF(first)));
end
if isempty(ready)
    save(fullfile(folder,'clinical_mr3_plan.mat'),'R','-v7.3');
    return;
end
if isfolder(o.detectorDir)
    addpath(o.detectorDir,'-begin');
end
assert(exist('detMEGspikes_MR3','file')==2,'Add the original detMEGspikes_MR3 detector.');
R.DetectorPath = which('detMEGspikes_MR3');
fprintf('MR3 detector: %s\n',R.DetectorPath);
detectorStamp = file_stamp(R.DetectorPath);
cfgdet = struct('dtype','meg','fs',NaN,'spikeband',[5 50],'statswin',2, ...
    'zthresh',5,'minterval',0.2,'revspikes',0,'statswinType','global');
R.DetectorOptions = rmfield(cfgdet,'fs'); % Fs is recorded per FIF in R.Runs.
selected = ready(1:min(numel(ready),o.maxRuns));
blocks = cell(numel(selected),1);
for k = 1:numel(selected)
    j = selected(k);
    detectorFile = char(T.DetectorFIF(j));
    fprintf('\nMR3 clinical recording %d/%d | %.9g Hz\n%s\n',k,numel(selected),T.DetectorHz(j),detectorFile);
    try
        [h,reader] = read_continuous_header(detectorFile);
        validate_header(h);
        assert(h.Fs==T.DetectorHz(j) && first_sample(h)==T.FirstSample(j) && reader==T.FIFReader(j), ...
            'The FIF sample clock or reader changed during the batch.');
        cfgdet.fs = double(h.Fs);
        spec = struct('Version','mr3_native_eve_v1','Input',detectorFile, ...
            'Source',char(T.RawFile(j)),'Patient',char(T.PatientID(j)), ...
            'RunKey',char(T.RunKey(j)),'InputStamp',file_stamp(detectorFile), ...
            'Detector',R.DetectorPath,'DetectorStamp',detectorStamp, ...
            'FirstSample',first_sample(h),'Samples',h.nSamples,'Options',cfgdet);
        if reader=="mne_raw"
            spec.FIFReader = char(reader);
        end
        runFolder = fullfile(eventDir,sprintf('run_%04d',j));
        [scan,reused] = run_or_reuse(T(j,:),j,h,cfgdet,spec,runFolder);
        T.CandidateEve(j) = string(scan.EveFile);
        T.Candidates(j) = scan.CandidateCount;
        T.Reviewable(j) = height(scan.Queue);
        T.Status(j) = "scanned";
        blocks{k} = scan.Queue;
        if reused, T.Status(j) = "reused"; end
        fprintf('%s %d candidates, %d reviewable, at %s\n', ...
            char(T.Status(j)),T.Candidates(j),T.Reviewable(j),scan.EveFile);
    catch ME
        T.Status(j) = "scan_failed";
        T.Error(j) = string(ME.message);
        warning('ClinicalMR3:Recording','%s\n%s',detectorFile,ME.message);
    end
    writetable(T,inventoryFile);
    done = nnz(T.Status(selected)=="scanned" | T.Status(selected)=="reused");
    failed = nnz(T.Status(selected)=="scan_failed");
    fprintf('MR3 progress: %d/%d processed | %d complete | %d failed | %d remaining\n', ...
        k,numel(selected),done,failed,numel(selected)-k);
end

R.Runs = T;
saved = ~cellfun(@isempty,blocks);
if any(saved)
    R.Queue = vertcat(blocks{saved});
    R.ReviewFile = fullfile(folder,'clinical_mr3_review_queue.csv');
    writetable(R.Queue,R.ReviewFile);
    fprintf('Unlabeled clinical MR3 review queue: %s\n',R.ReviewFile);
end
save(fullfile(folder,'clinical_mr3_plan.mat'),'R','-v7.3');
end

function T = input_runs(o)
fromAudit = strlength(string(o.auditFile))>0;
fromDataset = strlength(string(o.datasetFile))>0;
fromList = ~isempty(o.fifFiles);
assert(nnz([fromAudit fromDataset fromList])==1, ...
    'Supply exactly one input source: auditFile, datasetFile, or fifFiles.');
if fromAudit
    assert(isfile(o.auditFile),'Audit CSV missing: %s',char(o.auditFile));
    A = readtable(char(o.auditFile),'TextType','string');
    required = {'SubjectId','RawFile','RawFound','RunKey','ProcessingVariant'};
    assert(all(ismember(required,A.Properties.VariableNames)), ...
        'Use the Step0 audit with SubjectId, RawFile, RawFound, RunKey and ProcessingVariant.');
    raw = strtrim(string(A.RawFile(:)));
    found = ismember(lower(strtrim(string(A.RawFound(:)))),["1","true"]);
    A = A(found & ~ismissing(raw) & strlength(raw)>0,:);
    raw = strtrim(string(A.RawFile(:)));
    patient = patient_key(A.SubjectId);
    runKey = strtrim(string(A.RunKey(:)));
    variant = strtrim(string(A.ProcessingVariant(:)));
    assert(all(~ismissing(patient) & strlength(patient)>0) && ...
        all(~ismissing(runKey) & strlength(runKey)>0), 'An audited FIF lacks its patient or run key.');
elseif fromDataset
    assert(isfile(o.datasetFile),'Step13b dataset missing: %s',char(o.datasetFile));
    D = load(char(o.datasetFile),'ClinicalEpochs');
    assert(isfield(D,'ClinicalEpochs') && istable(D.ClinicalEpochs) && ...
        all(ismember({'Keep','raw_file','subject_key'},D.ClinicalEpochs.Properties.VariableNames)), ...
        'The combined dataset must contain the kept clinical FIF provenance.');
    C = D.ClinicalEpochs(logical(D.ClinicalEpochs.Keep),:);
    raw = strtrim(string(C.raw_file(:)));
    patient = patient_key(C.subject_key);
    assert(all(~ismissing(patient) & strlength(patient)>0), 'Invalid clinical patient ID.');
    runKey = strings(size(raw));
    variant = strings(size(raw));
else
    raw = strtrim(string(o.fifFiles));
    raw = raw(:);
    patient = strings(size(raw));
    runKey = strings(size(raw));
    variant = strings(size(raw));
end
assert(~isempty(raw) && all(~ismissing(raw) & strlength(raw)>0), ...
    'No clinical FIF paths matched the input.');
T = unique(table(patient,raw,runKey,variant, ...
    'VariableNames',{'PatientID','RawFile','RunKey','ProcessingVariant'}),'stable');
assert(numel(unique(T.RawFile))==height(T), ...
    'An identical raw FIF appears with inconsistent patient/run metadata.');
end

function [scan,reused] = run_or_reuse(run,index,h,cfgdet,spec,runFolder)
if ~isfolder(runFolder), mkdir(runFolder); end
manifest = fullfile(runFolder,'scan_result.mat');
if isfile(manifest)
    saved = load(manifest,'spec','scan');
    assert(isequaln(saved.spec,spec) && isfile(saved.scan.EveFile) && ...
        isequal(saved.scan.EveStamp,file_stamp(saved.scan.EveFile)), ...
        'Cached candidate scan changed. Use a fresh output folder: %s',runFolder);
    scan = saved.scan;
    reused = true;
    return;
end
lockFolder = fullfile(runFolder,'.scan_in_progress');
lock = javaObject('java.io.File',lockFolder);
assert(lock.mkdir(),'Scan already active or a prior lock remains: %s',lockFolder);
cleanup = onCleanup(@()rmdir(lockFolder)); %#ok<NASGU>
assert(~isfile(manifest),'Another process completed this run. Retry to reuse its candidate file.');

detectorFile = char(run.DetectorFIF);
first = spec.FirstSample;
fs = cfgdet.fs;
if run.FIFReader=="mne_raw"
    isMEG = startsWith(h.label,'MEG');
    assert(any(isMEG),'No MEG channels found in the continuous FIF.');
    names = h.label(isMEG);
    raw = h.orig.raw;
    signal = full(fiff_read_raw_segment(raw,first,double(raw.last_samp),find(isMEG)))*1e15;
else
    rawData = ft_preprocessing(struct('dataset',detectorFile,'channel',{{'meg','eog'}}));
    assert(numel(rawData.trial)==1 && rawData.fsample==fs, ...
        'Expected a full continuous read on the FIF sample clock.');
    names = rawData.label(:);
    isMEG = startsWith(names,'MEG');
    names = names(isMEG);
    signal = rawData.trial{1}(isMEG,:)*1e15;
    clear rawData
end
assert(isequal(size(signal),[numel(names), h.nSamples]), ...
    'Expected one full recording on the FIF sample clock.');
isMag = endsWith(names,'1');
isGrad = endsWith(names,'2') | endsWith(names,'3');
assert(any(isMag) && any(isGrad) && all(isMag | isGrad), ...
    'Expected Neuromag magnetometer and gradiometer labels.');
scale = median(abs(signal),2,'omitnan');
scale(scale==0) = 1;
assert(all(isfinite(scale)),'Invalid legacy channel median scale.');
normalized = signal./scale;
clear signal
[~,indices] = detMEGspikes_MR3(normalized,names,cfgdet);
clear normalized
gapSamples = samples_for_interval(cfgdet.minterval,fs);
indices = separated_indices(indices,h.nSamples,gapSamples);
absolute = first + indices - 1;
assert(isequal(file_stamp(detectorFile),spec.InputStamp) && ...
    isequal(file_stamp(spec.Detector),spec.DetectorStamp), ...
    'Recording or detector changed while the scan was running.');

attempt = tempname(runFolder);
mkdir(attempt);
[~,base] = fileparts(detectorFile);
eve = fullfile(attempt,[base '_spk_DS.eve']);
write_eve(eve,first,absolute,fs);
keep = indices > samples_for_interval(0.500,fs) & ...
    indices <= h.nSamples-samples_for_interval(1.025,fs);
chosen = absolute(keep);
center = (chosen-first)/fs;
n = numel(center);
reviewID = "mr3_" + string(index) + "_" + string(chosen);
Q = table(reviewID,repmat(run.PatientID,n,1),repmat(run.RawFile,n,1), ...
    repmat(run.DetectorFIF,n,1),repmat(string(eve),n,1),repmat(fs,n,1),repmat(first,n,1), ...
    chosen,center,center-0.500,center+1.025,strings(n,1),strings(n,1), ...
    'VariableNames',{'ReviewID','PatientID','RawFile','DetectorFIF','CandidateEve', ...
    'DetectorHz','FirstSample','CandidateSampleAbsolute','CenterSec', ...
    'ReviewFromSec','ReviewToSec','ReviewLabel','Reviewer'});
scan = struct('EveFile',eve,'EveStamp',file_stamp(eve),'CandidateCount',numel(absolute),'Queue',Q);
stage = fullfile(attempt,'scan_result.mat');
save(stage,'spec','scan','-v7.3');
[ok,msg] = movefile(stage,manifest);
assert(ok,'Could not save the completed scan: %s',msg);
reused = false;
end

function n = samples_for_interval(seconds,fs)
samples = seconds*double(fs);
n = ceil(samples-8*eps(max(1,samples)));
end

function keep = separated_indices(indices,nSamples,minGap)
candidates = unique(double(indices(:)));
assert(all(isfinite(candidates) & candidates==fix(candidates) & ...
    candidates>=1 & candidates<=nSamples), 'MR3 returned invalid local sample indices.');
selected = false(size(candidates));
last = -Inf;
for k = 1:numel(candidates)
    if candidates(k)-last>=minGap
        selected(k) = true;
        last = candidates(k);
    end
end
keep = candidates(selected);
end

function write_eve(file,first,samples,fs)
[fid,msg] = fopen(file,'w');
assert(fid>0,'Could not write %s: %s',file,msg);
cleanup = onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%d\t%.9f\t0\t0\ttest\n',first,first/fs);
if ~isempty(samples)
    fprintf(fid,'%d\t%.9f\t0\t5555\n',[samples.'; samples.'/fs]);
end
end

function [h,reader] = read_continuous_header(filename)
reader = "fieldtrip";
try
    h = ft_read_header(filename);
    if ~isfield(h,'orig') || ~isfield(h.orig,'isepoched') || ~h.orig.isepoched
        return;
    end
    reason = 'FieldTrip found an epochs block.';
catch ME
    if ~contains(ME.message,'fiff_read_epochs') && ...
            ~strcmp(ME.identifier,'MNE:fiff_read_epochs') && ...
            ~any(strcmp({ME.stack.name},'fiff_read_epochs'))
        rethrow(ME);
    end
    reason = ME.message;
end

% The audit names raw FIFs. Read the raw measurement only if it exists.
try
    assert_raw_measurement(filename);
    raw = fiff_setup_read_raw(filename,0);
catch ME
    error('ClinicalMR3:RawHeader','%s Continuous FIF read failed: %s',reason,ME.message);
end
h = struct('Fs',double(raw.info.sfreq),'nTrials',1, ...
    'nSamples',double(raw.last_samp)-double(raw.first_samp)+1, ...
    'label',{raw.info.ch_names(:)},'orig',struct('raw',raw,'sfreq',raw.info.sfreq));
reader = "mne_raw";
end

function assert_raw_measurement(filename)
[handle,tree] = fiff_open(filename);
cleanup = onCleanup(@()fclose(handle)); %#ok<NASGU>
[~,measurement] = fiff_read_meas_info(handle,tree);
tags = fiff_define_constants();
assert(isempty(fiff_dir_tree_find(measurement,tags.FIFFB_IAS_RAW_DATA)), ...
    'Use the MaxFilter-processed FIF for this recording.');
hasRaw = ~isempty(fiff_dir_tree_find(measurement,tags.FIFFB_RAW_DATA)) || ...
    ~isempty(fiff_dir_tree_find(measurement,tags.FIFFB_CONTINUOUS_DATA));
assert(hasRaw,'The FIF has no continuous raw MEG measurement.');
end

function validate_header(h)
assert(h.nTrials==1 && isfinite(h.Fs) && h.Fs>100 && ...
    isfinite(h.nSamples) && h.nSamples>=1 && h.nSamples==fix(h.nSamples), ...
    'Expected continuous MEG with native sampling above 100 Hz for a 5-50 Hz detector.');
if isfield(h,'orig') && isfield(h.orig,'sfreq')
    assert(abs(double(h.orig.sfreq)-double(h.Fs))<=8*eps(double(h.Fs)), ...
        'FieldTrip and FIF header sample rates disagree.');
end
end

function first = first_sample(h)
assert(isfield(h,'orig') && isfield(h.orig,'raw') && isfield(h.orig.raw,'first_samp'), ...
    'FIF header lacks the original first sample required for MNE EVE timing.');
first = double(h.orig.raw.first_samp);
validateattributes(first,{'numeric'},{'real','finite','integer','scalar'});
end

function verify_downsampled_pair(source,h,path)
assert(h.Fs==200 && source.nTrials==1 && h.nTrials==1, ...
    'Mapped detector FIF must be a continuous 200-Hz copy of %s.',char(path));
starts = [first_sample(source)/source.Fs first_sample(h)/h.Fs];
duration = [(source.nSamples-1)/source.Fs (h.nSamples-1)/h.Fs];
assert(abs(diff(starts))<=1/h.Fs+1e-9 && abs(diff(duration))<=1/h.Fs+1e-9, ...
    'Mapped FIF differs in start clock or duration: %s',char(path));
a = upper(erase(strtrim(string(source.label(:)))," "));
b = upper(erase(strtrim(string(h.label(:)))," "));
assert(isequal(sort(a(startsWith(a,"MEG"))),sort(b(startsWith(b,"MEG")))), ...
    'Mapped FIF differs in MEG channels: %s',char(path));
end

function key = patient_key(value)
key = regexprep(lower(strtrim(string(value(:)))),'[^a-z0-9]','');
end

function stamp = file_stamp(path)
d = dir(path);
assert(isscalar(d) && ~d.isdir,'Expected one file: %s',path);
stamp = [d.bytes d.datenum];
end
