function R = Step13b_Rebuild_ManojPlusClinical_Paired5to50(referenceFile, outFile, dryRun)
% Re-extract exactly the saved 1–70 Hz events with a 5–50 Hz band-pass.
% Supports Manoj + Clinical datasets with optional sampled background rows.
% Disable the notch and DFT cleanup; recompute Normalization C per run.
% Requires the updated SpikeScout_Prepare_Run_C supporting both bands.

if nargin < 3, dryRun = true; end
assert(isfile(referenceFile), 'Reference dataset not found.');
assert(isscalar(dryRun) && islogical(dryRun), 'dryRun must be true or false.');
D = load(referenceFile,'buildInfo','normalizationC','preprocessSpec', ...
    'chanLabels','EventPlan','ClinicalEpochs','CombinedSummary','RunRecords', ...
    'event_uid_train','event_uid_val','event_uid_test', ...
    'y_train','y_val','y_test','subject_id_train','subject_id_val','subject_id_test');
assert(D.buildInfo.complete && isequal(D.buildInfo.windowSec,[-0.25 0.5]) && ...
    strcmp(D.normalizationC.version,'run_type_robust_v1') && ...
    isequal(D.preprocessSpec.bpFreq,[1 70]) && ...
    strcmp(D.preprocessSpec.lineNoiseMethod,'notch') && numel(D.chanLabels)==306, ...
    'Expected a completed combined 1–70 Hz notch dataset.');

P = D.EventPlan(D.EventPlan.Keep,:);
manoj = table(string(P.Split),double(P.SplitRow),string(P.EventUID), ...
    string(P.RawFile),double(P.OnsetSec),double(P.Label),string(P.Subject), ...
    'VariableNames',{'Split','EpochRow','EventUID','RawFile','OnsetSec','Label','Subject'});
clinical = D.ClinicalEpochs;
kept = clinical(clinical.Keep,:);
added = table(repmat("train",height(kept),1),double(kept.output_array_row), ...
    string(kept.event_uid),string(kept.raw_file),double(kept.onset_local_seconds), ...
    ones(height(kept),1),string(kept.subject), ...
    'VariableNames',manoj.Properties.VariableNames);
E = [manoj; added];
assert(height(added)==D.CombinedSummary.NClinicalTrain && ...
    height(manoj(manoj.Split=="train",:))==D.CombinedSummary.NManojTrain, ...
    'Source provenance counts disagree with the combined dataset.');

% Reuse the sampled background windows at their original onsets and rows.
sourceInfo = whos('-file',referenceFile);
hasBackground = ismember('BackgroundEpochs',{sourceInfo.name});
nBackground = 0;
if hasBackground
    B = load(referenceFile,'BackgroundEpochs');
    background = B.BackgroundEpochs;
    required = {'Keep','output_array_row','EventUID','RawFile','OnsetSec', ...
        'Label','Subject','ScaleMag','ScaleGrad'};
    assert(istable(background) && all(ismember(required,background.Properties.VariableNames)), ...
        'The reference background table lacks extraction provenance.');
    keptBackground = background(background.Keep,:);
    nBackground = height(keptBackground);
    assert(all(keptBackground.Label==0), 'Expected no-spike labels for sampled backgrounds.');
    backgroundPlan = table(repmat("train",nBackground,1), ...
        double(keptBackground.output_array_row),string(keptBackground.EventUID), ...
        string(keptBackground.RawFile),double(keptBackground.OnsetSec), ...
        double(keptBackground.Label),string(keptBackground.Subject), ...
        'VariableNames',manoj.Properties.VariableNames);
    E = [E; backgroundPlan];
end
if ismember('NBackgroundTrain',D.CombinedSummary.Properties.VariableNames)
    assert(nBackground==D.CombinedSummary.NBackgroundTrain, ...
        'Saved background rows disagree with the reference dataset summary.');
end
assert(all(isfinite(E.OnsetSec) & E.OnsetSec>=0) && ...
    all(~ismissing(E.RawFile) & strlength(E.RawFile)>0) && ...
    all(~ismissing(E.EventUID) & strlength(E.EventUID)>0) && ...
    all(ismember(E.Split,["train","val","test"])) && ...
    numel(unique(E.EventUID))==height(E), 'Invalid or duplicate saved events.');

reference = matfile(referenceFile);
splits = ["train","val","test"];
N = zeros(size(splits));
for k = 1:numel(splits)
    split = splits(k);
    Xvar = char("X_"+split);
    savedUID = string(D.("event_uid_"+split)(:));
    savedY = double(D.("y_"+split)(:));
    savedSubjects = string(D.("subject_id_"+split)(:));
    T = sortrows(E(E.Split==split,:),'EpochRow');
    N(k) = height(T);
    assert(isequal(T.EpochRow,(1:N(k))') && ...
        isequal(T.EventUID,savedUID) && isequal(T.Label,savedY) && ...
        isequal(T.Subject,savedSubjects) && ...
        isequal(size(reference,Xvar),[N(k),306,151]), ...
        'Saved event IDs, labels, subjects, or array rows disagree in %s.',split);
end
clear reference

rawFiles = unique(E.RawFile,'stable');
missing = ~isfile(rawFiles);
if any(missing)
    error('%d saved raw recordings are unavailable on this host. First missing FIF:\n%s', ...
        nnz(missing),rawFiles(find(missing,1,'first')));
end
assert(height(unique(E(:,{'RawFile','Split'})))==numel(rawFiles), ...
    'A raw recording is represented in more than one split.');
R = struct('outFile',char(outFile),'nTrain',N(1),'nVal',N(2),'nTest',N(3), ...
    'nClinicalTrain',height(added),'nBackgroundTrain',nBackground, ...
    'nRuns',numel(rawFiles),'dryRun',dryRun);
fprintf('Paired plan: %d train (%d clinical, %d sampled background), %d val, %d test across %d runs.\n', ...
    N(1),height(added),nBackground,N(2),N(3),numel(rawFiles));
if dryRun
    fprintf('Dry run passed. No arrays were written.\n');
    return
end

helpers = {'SpikeScout_Prepare_Run_C','SpikeScout_Epochs_C', ...
    'SpikeScout_NormalizationC','SpikeScout_Notch60_C'};
assert(all(cellfun(@(name) exist(name,'file')==2,helpers)), ...
    'Add the updated Experiment C helpers to the MATLAB path.');
prepareFile = which('SpikeScout_Prepare_Run_C');
assert(contains(fileread(prepareFile),'[5 50]'), ...
    'MATLAB resolved the old 1–70-only run preprocessor: %s',prepareFile);
ftRoot = '/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022';
assert(startsWith(which('ft_read_header'),[ftRoot filesep]) && ...
    startsWith(which('fiff_find_evoked'),[ftRoot filesep]), ...
    'Initialize one clean FieldTrip 2022 and MNE MATLAB installation before extraction.');

working = [char(outFile) '.building.mat'];
assert(~isfile(outFile) && ~isfile(working), 'Choose a fresh output filename.');
[ok,msg] = copyfile(referenceFile,working);
assert(ok,'Could not stage a reference copy: %s',msg);
buildInfo = D.buildInfo;
buildInfo.complete = false;
save(working,'buildInfo','-append');
M = matfile(working,'Writable',true);

RunRecords = D.RunRecords;
manojRaw = string(cellfun(@(r) r.rawFile,RunRecords,'UniformOutput',false));
assert(numel(unique(manojRaw))==numel(manojRaw), ...
    'Multiple original run-QC records refer to one raw path.');
preprocessSpec = D.preprocessSpec;
preprocessSpec.bpFreq = [5 50];
preprocessSpec.lineNoiseMethod = 'none';
preprocessSpec.lineFrequency = 0;
preprocessSpec.notchBandHz = [];
preprocessSpec.notchDesignOrder = [];
preprocessSpec.channelLabels = D.chanLabels;
audit = table(rawFiles,strings(numel(rawFiles),1),zeros(numel(rawFiles),1), ...
    nan(numel(rawFiles),1),nan(numel(rawFiles),1), ...
    'VariableNames',{'RawFile','Split','Epochs','ScaleMag','ScaleGrad'});
written = zeros(size(N));
for k = 1:numel(rawFiles)
    T = sortrows(E(E.RawFile==rawFiles(k),:),'EpochRow');
    split = T.Split(1);
    Xvar = char("X_"+split);
    runIndex = find(manojRaw==rawFiles(k));
    prep = preprocessSpec;
    if ~isempty(runIndex)
        % Preserve the original run-specific channel and interval exclusions.
        prep = RunRecords{runIndex}.options;
        prep.bpFreq = [5 50];
        prep.lineNoiseMethod = 'none';
        prep.lineFrequency = 0;
        prep.notchBandHz = [];
        prep.notchDesignOrder = [];
        prep.channelLabels = D.chanLabels;
    end
    fprintf('Paired 5–50 Hz run %d/%d | %s | %d epochs\n', ...
        k,numel(rawFiles),split,height(T));
    prepared = SpikeScout_Prepare_Run_C(char(rawFiles(k)),prep);
    assert(isequal(prepared.options.bpFreq,[5 50]) && prepared.Fs==200 && ...
        strcmp(prepared.options.lineNoiseMethod,'none') && ...
        prepared.options.lineFrequency==0, 'Unexpected paired preprocessing settings.');
    [X,A] = SpikeScout_Epochs_C(prepared,T.OnsetSec,D.buildInfo.windowSec);
    if ~all(A.Keep)
        dropped = T(~A.Keep,:);
        dropped.Reason = A.Reason(~A.Keep);
        droppedFile = [working '.dropped.csv'];
        writetable(dropped,droppedFile);
        error('Paired event check failed. No final file was published. See %s.',droppedFile);
    end
    assert(isequal(size(X),[height(T),306,151]),'Unexpected re-extracted epoch geometry.');
    boundaries = [1; find(diff(T.EpochRow)~=1)+1; height(T)+1];
    for b = 1:numel(boundaries)-1
        local = boundaries(b):boundaries(b+1)-1;
        dest = T.EpochRow(local(1)):T.EpochRow(local(end));
        M.(Xvar)(dest,1:306,1:151) = X(local,:,:);
    end
    written(splits==split) = written(splits==split)+height(T);
    audit.Split(k) = split;
    audit.Epochs(k) = height(T);
    audit.ScaleMag(k) = prepared.normalization.scaleMag;
    audit.ScaleGrad(k) = prepared.normalization.scaleGrad;
    if ~isempty(runIndex)
        RunRecords{runIndex} = rmfield(prepared,{'data','goodSamples'});
    end
    clinicalRows = clinical.Keep & string(clinical.raw_file)==rawFiles(k);
    clinical.ScaleMag(clinicalRows) = audit.ScaleMag(k);
    clinical.ScaleGrad(clinicalRows) = audit.ScaleGrad(k);
    if hasBackground
        backgroundRows = background.Keep & string(background.RawFile)==rawFiles(k);
        background.ScaleMag(backgroundRows) = audit.ScaleMag(k);
        background.ScaleGrad(backgroundRows) = audit.ScaleGrad(k);
    end
    clear X prepared
end
assert(isequal(written,N),'A split did not get every reference epoch.');
clear M

ClinicalEpochs = clinical;
PairedRunSummary = audit;
buildInfo.complete = true;
buildInfo.pairedBandpass = struct('referenceFile',char(referenceFile), ...
    'bpFreq',[5 50],'lineNoiseMethod','none','lineFrequency',0, ...
    'keptAllReferenceRows',true,'nBackgroundTrain',nBackground, ...
    'note','PairedRunSummary lists the scales for all rebuilt runs. Original RunSummary records the 1–70 Hz source build.');
save(working,'preprocessSpec','buildInfo','ClinicalEpochs','RunRecords','PairedRunSummary','-append');
if hasBackground
    BackgroundEpochs = background;
    save(working,'BackgroundEpochs','-append');
end
assert(~isfile(outFile),'The final destination appeared during extraction.');
[ok,msg] = movefile(working,outFile);
assert(ok,'Could not finalize paired dataset: %s',msg);
disp(D.CombinedSummary)
fprintf('Saved paired 5–50 Hz dataset: %s\n',outFile);
end