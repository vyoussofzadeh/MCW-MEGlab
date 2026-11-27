function results = Step13b_Build_ManojPlusClinical_Dataset(optsIn)
% Append clinical positive epochs to Manoj TRAIN; preserve validation/test.
% Uses the same FieldTrip resampling and wide-epoch Butterworth filtering
% as the original Manoj builder, followed by its fixed training mu/sig.
% Four new patients are reserved by the Step13a patient-level plan.
%
% After reviewing the onset-QA examples:
%   opts.clinicalQCConfirmed = true;
%   results = Step13b_Build_ManojPlusClinical_Dataset(opts);
% Preview without extracting raw data:
%   results = Step13b_Build_ManojPlusClinical_Dataset(struct('dryRun',true));

if nargin<1 || isempty(optsIn), optsIn = struct(); end
if ispc, megRoot = 'Z:\'; else, megRoot = '/MEG_data'; end
dataRoot = fullfile(megRoot,'AHW_SpikeAnalysis','Processed');
opts.manojDatasetFile = fullfile(dataRoot,'Spike-NoSpike_Mat_files_candidateRejected', ...
    'dataset_DL_ready_candidateRejected_ManojOnly_win_m250_p500_bp5_50.mat');
opts.planFile = fullfile(dataRoot,'ClinicalMarkedSpikes', ...
    'BDIP_20260728_20261028_onsetQA_v2','training_plan_v1','clinical_event_split_plan.csv');
opts.channelMetadataFile = fullfile(megRoot,'MEG_Tools','SpikeScout','model', ...
    'DL_ManojHardNegative_SpikeScoutBundle_ready_20261027.mat');
opts.ftRoot = fullfile(megRoot,'MEG_Tools','fieldtrip','fieldtrip_2022');
opts.outFile = fullfile(dataRoot,'ClinicalMarkedSpikes', ...
    'dataset_DL_ready_ManojPlusClinical_win_m250_p500_bp5_50.mat');
opts.clinicalQCConfirmed = false;
opts.dryRun = false;
opts.verifyOriginalSplits = true;
fields = fieldnames(optsIn);
for ii = 1:numel(fields), opts.(fields{ii}) = optsIn.(fields{ii}); end
assert(exist('Step13b_Finalize_ManojPlusClinical_Dataset','file')==2, ...
    'Copy Step13b_Finalize_ManojPlusClinical_Dataset.m beside this builder first.');
assert(isfile(opts.manojDatasetFile),'Missing Manoj dataset:\n%s',opts.manojDatasetFile);
assert(isfile(opts.planFile),'Missing fixed clinical split plan:\n%s',opts.planFile);
assert(isfile(opts.channelMetadataFile),'Missing training channel metadata:\n%s',opts.channelMetadataFile);

H = load(opts.manojDatasetFile,'y_train','y_val','y_test', ...
    'subject_id_train','subject_id_val','subject_id_test','base_train', ...
    'mu','sig','Fs','dataset','consensus');
mSource = matfile(opts.manojDatasetFile);
sz = size(mSource,'X_train');
C = sz(2); T = sz(3); Fs = double(H.Fs);
assert(C==306 && T==151 && Fs==200,'Unexpected original Manoj dataset dimensions.');
R = load(opts.channelMetadataFile,'spikeScoutMeta');
chanLabels = cellstr(string(R.spikeScoutMeta.chanLabels(:)));
assert(numel(chanLabels)==C,'Channel metadata count differs from the dataset.');
assert(isequal(single(R.spikeScoutMeta.mu(:)),single(H.mu(:))) && ...
    isequal(single(R.spikeScoutMeta.sig(:)),single(H.sig(:))), ...
    'Reference bundle and Manoj dataset have different normalization.');

Clinical = readtable(opts.planFile);
required = {'subject','study_token','raw_file','sample_absolute', ...
    'raw_first_sample','native_sfreq','onset_local_seconds','clinical_split', ...
    'selected_clinical_spike_candidate','onset_in_recording','event_uid'};
assert(all(ismember(required,Clinical.Properties.VariableNames)), ...
    'Clinical plan is missing required columns.');
roles = string(Clinical.clinical_split);
Clinical = Clinical(ismember(roles,["train","reserved_positive_only"]),:);
roles = string(Clinical.clinical_split);
assert(~isempty(Clinical),'Clinical split plan contains no usable rows.');
assert(all(to_bool(Clinical.selected_clinical_spike_candidate)) && ...
    all(to_bool(Clinical.onset_in_recording)), ...
    'Clinical rows must have selected labels and valid imported onset times.');
rawFiles = string(Clinical.raw_file);
for ii = 1:numel(rawFiles), rawFiles(ii) = remap_meg_path(rawFiles(ii),megRoot); end
Clinical.raw_file = rawFiles;
eventKeys = rawFiles+"|"+string(to_double(Clinical.sample_absolute));
assert(numel(unique(eventKeys))==height(Clinical),'Clinical plan has duplicate physical events.');
oldTrain = normalized_subjects(H.subject_id_train);
oldVal = normalized_subjects(H.subject_id_val);
oldTest = normalized_subjects(H.subject_id_test);
assert(isempty(intersect(oldTrain,oldVal)) && isempty(intersect(oldTrain,oldTest)) && ...
    isempty(intersect(oldVal,oldTest)),'Original subject groups overlap.');
newSubjects = normalized_subjects(Clinical.subject);
assert(~any(ismember(newSubjects,[oldVal; oldTest])), ...
    'Clinical training/reserved patients overlap the original validation/test patients.');
reservedSubjects = unique(newSubjects(roles=="reserved_positive_only"));
assert(isempty(intersect(reservedSubjects,oldTrain)) && ...
    isempty(intersect(reservedSubjects,unique(newSubjects(roles=="train")))), ...
    'A reserved clinical patient was already used in training.');

results = struct('outFile',opts.outFile,'nOriginalTrain',numel(H.y_train), ...
    'nPlannedClinicalTrain',sum(roles=="train"), ...
    'nPlannedReservedPositive',sum(roles=="reserved_positive_only"));
fprintf('\nOriginal Manoj training: %d spikes | %d rejected candidates.\n', ...
    sum(H.y_train==1),sum(H.y_train==0));
fprintf('Clinical plan: %d training positives from %d patients; %d reserved positives from %d patients.\n', ...
    results.nPlannedClinicalTrain,numel(unique(newSubjects(roles=="train"))), ...
    results.nPlannedReservedPositive,numel(reservedSubjects));
fprintf('Final windows: -250 to +500 ms, 200 Hz, 306 channels; fixed Manoj normalization.\n');
if opts.dryRun
    fprintf('Preview only: no output dataset or raw-data extraction performed.\n');
    return;
end
assert(opts.clinicalQCConfirmed, ...
    ['Review the onset-QA plots first, then run with ', ...
    'opts.clinicalQCConfirmed=true. The review checklist is not automatically signed.']);
reviewFile = fullfile(fileparts(fileparts(opts.planFile)),'onset_QA_review_queue.csv');
if isfile(reviewFile)
    Q = readtable(reviewFile);
    for field = {'timing_alignment_reviewed','label_reviewed'}
        name = field{1};
        if ismember(name,Q.Properties.VariableNames)
            rejected = ismember(lower(strtrim(string(Q.(name)))), ...
                ["no","false","0","fail","incorrect"]);
            assert(~any(rejected),'The onset-QA checklist contains rejected entries. Resolve them before extraction.');
        end
    end
end
assert(isfolder(opts.ftRoot),'FieldTrip not found:\n%s',opts.ftRoot);
assert(~isfile(opts.outFile),'Output exists; choose a fresh opts.outFile:\n%s',opts.outFile);
workingFile = [opts.outFile '.building.mat'];
assert(~isfile(workingFile),'An unfinished build already exists:\n%s',workingFile);
addpath(opts.ftRoot); ft_defaults;
fprintf('Copying original dataset to a separate build file...\n');
[ok,msg] = copyfile(opts.manojDatasetFile,workingFile);
assert(ok,'Could not copy original dataset: %s',msg);
mOut = matfile(workingFile,'Writable',true);
muSingle = single(H.mu(:)); sigSingle = single(H.sig(:));
assert(all(isfinite(muSingle)) && all(isfinite(sigSingle)) && all(sigSingle>0), ...
    'Invalid original normalization.');
wideOffsets = -100:205; % -0.500 to +1.025 seconds at 200 Hz
crop = find(wideOffsets>=-50 & wideOffsets<=100);
[b,a] = butter(4,[5 50]/(Fs/2),'bandpass');
uniqueRaw = unique(rawFiles,'stable');
keptRows = zeros(0,1); outputRows = zeros(0,1); targetSamples = zeros(0,1);
quantizationMs = zeros(0,1);
auditRows = cell(0,5);
nClinicalTrain = 0; nReserved = 0;

for rr = 1:numel(uniqueRaw)
    rawFile = char(uniqueRaw(rr));
    selectedRows = find(rawFiles==uniqueRaw(rr));
    fprintf('\nClinical raw %d/%d | %d marks:\n%s\n',rr,numel(uniqueRaw),numel(selectedRows),rawFile);
    assert(isfile(rawFile),'Clinical raw FIF is missing:\n%s',rawFile);
    hdr = ft_read_header(rawFile);
    assert(all(abs(to_double(Clinical.native_sfreq(selectedRows))-double(hdr.Fs))<1e-6), ...
        'Manifest/header sampling rates differ:\n%s',rawFile);
    try
        headerFirst = double(hdr.orig.raw.first_samp);
    catch
        headerFirst = NaN; % do not invent a zero first sample
    end
    if isfinite(headerFirst)
        assert(all(to_double(Clinical.raw_first_sample(selectedRows))==headerFirst), ...
            'Manifest/header first samples differ:\n%s',rawFile);
    end
    cfg = []; cfg.dataset = rawFile; cfg.continuous = 'yes'; cfg.channel = 'MEG';
    data = ft_preprocessing(cfg);
    sourceLabels = normalized_channels(data.label);
    [found,order] = ismember(normalized_channels(chanLabels),sourceLabels);
    assert(all(found) && numel(unique(order))==C, ...
        'Clinical raw file lacks the model channel set:\n%s',rawFile);
    data.trial{1} = data.trial{1}(order,:);
    data.label = chanLabels;
    if abs(data.fsample-Fs)>1e-6
        cfg = []; cfg.resamplefs = Fs; cfg.detrend = 'no'; cfg.demean = 'no';
        data = ft_resampledata(cfg,data);
    end
    assert(abs(data.fsample-Fs)<1e-6,'Unexpected resampled sampling rate.');
    x = data.trial{1};
    for jj = 1:numel(selectedRows)
        row = selectedRows(jj);
        localSec = (to_double(Clinical.sample_absolute(row))- ...
            to_double(Clinical.raw_first_sample(row)))/to_double(Clinical.native_sfreq(row));
        storedLocal = to_double(Clinical.onset_local_seconds(row));
        assert(abs(localSec-storedLocal)<=0.5001/to_double(Clinical.native_sfreq(row)), ...
            'Clinical onset clock failed verification at plan row %d.',row);
        center = round(localSec*Fs)+1; % one-based index; first_samp already removed once
        index = center+wideOffsets;
        if index(1)<1 || index(end)>size(x,2)
            auditRows(end+1,:) = {char(string(Clinical.event_uid(row))),row, ...
                char(roles(row)),'skipped_filter_context_boundary',NaN}; %#ok<AGROW>
            continue;
        end
        % Original Step1 saved single-precision wide epochs before Step4
        % converted them to double for filtfilt. Match that sequence.
        wide = double(single(x(:,index)));
        if any(~isfinite(wide(:)))
            auditRows(end+1,:) = {char(string(Clinical.event_uid(row))),row, ...
                char(roles(row)),'skipped_nonfinite_data',NaN}; %#ok<AGROW>
            continue;
        end
        filtered = filtfilt(b,a,wide')';
        epoch = single(filtered(:,crop));
        epoch = bsxfun(@rdivide,bsxfun(@minus,epoch,muSingle),sigSingle);
        assert(all(isfinite(epoch(:))),'Nonfinite normalized clinical epoch.');
        epoch = reshape(epoch,[1 C T]);
        if roles(row)=="train"
            nClinicalTrain = nClinicalTrain+1;
            outRow = numel(H.y_train)+nClinicalTrain;
            mOut.X_train(outRow,:,:) = epoch;
        else
            nReserved = nReserved+1;
            outRow = nReserved;
            if nReserved==1, mOut.X_clinical_holdout = epoch;
            else, mOut.X_clinical_holdout(outRow,:,:) = epoch; end
        end
        keptRows(end+1,1) = row; outputRows(end+1,1) = outRow; %#ok<AGROW>
        targetSamples(end+1,1) = center; %#ok<AGROW>
        quantizationMs(end+1,1) = 1000*((center-1)/Fs-localSec); %#ok<AGROW>
        auditRows(end+1,:) = {char(string(Clinical.event_uid(row))),row, ...
            char(roles(row)),'kept',outRow}; %#ok<AGROW>
    end
    clear data x wide filtered epoch
end
assert(nClinicalTrain>0,'No clinical training epochs survived extraction.');
if nReserved==0, mOut.X_clinical_holdout = zeros(0,C,T,'single'); end
ClinicalEpochs = Clinical(keptRows,:);
ClinicalEpochs.output_array_row = outputRows;
ClinicalEpochs.center_sample_200Hz_matlab = targetSamples;
ClinicalEpochs.resampling_quantization_ms = quantizationMs;
isClinicalTrain = string(ClinicalEpochs.clinical_split)=="train";
ClinicalHoldout = ClinicalEpochs(~isClinicalTrain,:);
newBase = string(ClinicalEpochs.subject)+"_"+string(ClinicalEpochs.study_token)+"_"+ ...
    string(ClinicalEpochs.run);
y_train = [double(H.y_train(:)); ones(nClinicalTrain,1)];
subject_id_train = [cellstr(string(H.subject_id_train(:))); ...
    cellstr(string(ClinicalEpochs.subject(isClinicalTrain)))];
base_train = [cellstr(string(H.base_train(:))); cellstr(newBase(isClinicalTrain))];
trainSubj = unique(subject_id_train,'stable');
training_source = [repmat({'manoj_reviewer'},numel(H.y_train),1); ...
    repmat({'clinical_report_positive'},nClinicalTrain,1)];
y_clinical_holdout = ones(nReserved,1);
subject_id_clinical_holdout = cellstr(string(ClinicalHoldout.subject));
clinical_holdout_positive_only = true;
ExtractionAudit = cell2table(auditRows,'VariableNames', ...
    {'EventUID','PlanRow','ClinicalSplit','Status','OutputArrayRow'});
buildInfo = struct('originalManojDatasetFile',opts.manojDatasetFile, ...
    'clinicalSplitPlanFile',opts.planFile,'clinicalQCConfirmed',true, ...
    'nOriginalTrain',numel(H.y_train),'nClinicalTrain',nClinicalTrain, ...
    'nReservedClinicalPositives',nReserved,'created',datestr(now));
buildInfo.preprocessing = 'FieldTrip continuous resample to 200 Hz; 306-sample wide epochs; butter(4,[5 50]/100), filtfilt; crop -250:+500 ms; fixed original Manoj mu/sig.';
buildInfo.clock = '(absolute native sample - raw.first_samp)/native Fs; round(localSec*200)+1; no peak snapping.';
buildInfo.holdoutLimitation = 'Clinical holdout contains positives only; do not compute specificity, precision, BA, AUROC, or AP from it.';
dataset = H.dataset;
dataset.y_train = y_train; dataset.subject_id_train = subject_id_train;
dataset.base_train = base_train; dataset.trainSubj = trainSubj;
dataset.chanLabels = chanLabels; dataset.buildInfo = buildInfo;
dataset.note = 'Original Manoj training plus clinical positives; original validation/test preserved; additional clinical positive-only holdout.';
consensus = H.consensus;
consensus.crossReviewerPolicy = 'Manoj accepted/rejected candidates plus report-derived clinical positives.';
consensus.auditAppliesTo = 'Original Manoj rows only; clinical provenance is in ClinicalEpochs.';
dataset.consensus = consensus;
Tsummary = table(numel(y_train),sum(y_train==1),sum(y_train==0), ...
    nClinicalTrain,nReserved,numel(H.y_val),numel(H.y_test), ...
    'VariableNames',{'N_train','N_train_spike','N_train_nospike', ...
    'N_clinical_train','N_clinical_reserved_positive','N_val','N_test'});
FsModel = Fs; Cmodel = C; Tmodel = T; %#ok<NASGU>
save(workingFile,'dataset','y_train','subject_id_train','base_train','trainSubj', ...
    'chanLabels','training_source','y_clinical_holdout','subject_id_clinical_holdout', ...
    'clinical_holdout_positive_only','ClinicalEpochs','ClinicalHoldout', ...
    'ExtractionAudit','buildInfo','consensus','Tsummary','FsModel','Cmodel','Tmodel','-append');
writtenSize = size(mOut,'X_train');
assert(writtenSize(1)==numel(y_train),'Training arrays/labels differ in length.');
clear mOut mSource
finalizeOpts = struct('outFile',opts.outFile,'verifyOriginalSplits',opts.verifyOriginalSplits);
finalResults = Step13b_Finalize_ManojPlusClinical_Dataset(finalizeOpts);
fields = fieldnames(finalResults);
for ii = 1:numel(fields), results.(fields{ii}) = finalResults.(fields{ii}); end
end

function values = to_double(values)
if isnumeric(values) || islogical(values), values = double(values);
else, values = str2double(string(values)); end
end

function values = to_bool(values)
if islogical(values), return; end
if isnumeric(values), values = values~=0;
else, values = ismember(lower(strtrim(string(values))),["true","yes","1"]); end
end

function values = normalized_subjects(values)
values = regexprep(lower(string(values(:))),'[^a-z0-9]','');
end

function values = normalized_channels(values)
values = upper(regexprep(string(values(:)),'\s+',''));
end

function path = remap_meg_path(path,megRoot)
path = char(path);
if ~ispc && ~isempty(regexp(path,'^[Zz]:[\\/]','once'))
    path = fullfile(megRoot,strrep(path(4:end),'\','/'));
elseif ispc && strncmp(path,'/MEG_data/',10)
    path = fullfile(megRoot,strrep(path(11:end),'/','\'));
end
path = string(path);
end
