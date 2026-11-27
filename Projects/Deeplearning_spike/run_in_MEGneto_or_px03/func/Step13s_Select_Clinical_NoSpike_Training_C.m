function P = Step13s_Select_Clinical_NoSpike_Training_C(datasetFile, opts)
% Create a capped MR3 negative training dataset from a completed Step13q MAT.
% Keep all original training rows and both original held-out splits.
% Optional opts.maxPerRun (12), opts.outFile, and opts.dryRun (false).
% Requires Step14i_Write_Pooled_Transient_Fold to copy waveforms in chunks.

if nargin<2, opts=struct(); end
o=struct('maxPerRun',12,'outFile','','dryRun',false);
assert(isstruct(opts) && isscalar(opts),'Supply one options struct.');
for name=fieldnames(opts).'
    assert(isfield(o,name{1}),'Unknown option: %s',name{1});
    o.(name{1})=opts.(name{1});
end
validateattributes(o.maxPerRun,{'numeric'},{'scalar','integer','positive','finite'});
assert(isscalar(o.dryRun)&&ismember(o.dryRun,[0 1]),'dryRun must be true or false.');
assert(isfile(datasetFile),'Select the completed Step13q dataset.');
[ok,entry]=fileattrib(char(datasetFile));
assert(ok && isscalar(entry),'Cannot resolve the completed Step13q dataset.');
datasetFile=entry.Name;
stamp=file_stamp(datasetFile);
[outDir,stem]=fileparts(datasetFile);
outFile=char(o.outFile);
if isempty(outFile)
    outFile=fullfile(outDir,sprintf('%s_cap%d_nooverlap.mat',stem,o.maxPerRun));
end
[outDir,stem,extension]=fileparts(outFile);
if isempty(outDir), outDir=pwd; end
outFile=fullfile(outDir,[stem extension]);
assert(strcmpi(extension,'.mat') && (o.dryRun || (~isfile(outFile) && ~isfolder(outFile))), ...
    'Choose a new .mat output path: %s',outFile);

waveforms={'X_train','X_val','X_test'};
trainFields={'y_train','subject_id_train','event_uid_train','base_train', ...
    'training_source','negative_source_train'};
required=[waveforms trainFields {'ClinicalNoSpikeEpochs','ClinicalNoSpikeReviewAudit', ...
    'CombinedSummary','buildInfo','normalizationC','preprocessSpec','chanLabels', ...
    'FsModel','Cmodel','Tmodel','y_val','y_test','subject_id_val','subject_id_test', ...
    'event_uid_val','event_uid_test'}];
vars=whos('-file',datasetFile);
names={vars.name};
assert(all(ismember(required,names)),'The Step13q dataset is missing required metadata.');
metadata=setdiff(names,waveforms,'stable');
D=load(datasetFile,metadata{:});
assert(D.buildInfo.complete && isfield(D.buildInfo,'clinicalNoSpikeAddition') && ...
    strcmp(D.buildInfo.clinicalNoSpikeAddition.Version,'mr3_reference_clinical_nospike_C_v1') && ...
    isequal([D.FsModel D.Cmodel D.Tmodel],[200 306 151]), ...
    'Expected completed MR3 reference-negative additions from Step13q.');
nTrain=numel(D.y_train);
for field=trainFields
    assert(isvector(D.(field{1}))&&numel(D.(field{1}))==nTrain, ...
        'Training metadata is out of alignment: %s',field{1});
end
for field=setdiff(names(endsWith(names,'_train')),[waveforms trainFields])
    entry=vars(strcmp(names,field{1}));
    sizeIn=entry.size;
    assert(~(sizeIn(1)==nTrain || (numel(sizeIn)==2 && prod(sizeIn)==nTrain)), ...
        'Unsupported training-row metadata: %s',field{1});
end

C=D.ClinicalNoSpikeEpochs;
required={'Keep','output_array_row','RawFile','PatientID','Subject','EventUID', ...
    'SampleDS','OnsetSec','Label','Reason'};
assert(istable(C) && all(ismember(required,C.Properties.VariableNames)), ...
    'Clinical no-spike metadata is incomplete.');
assert(all(ismember(C.Keep,[0 1])),'Clinical no-spike QC flags must be binary.');
C=C(logical(C.Keep),:);
[~,order]=sort(double(C.output_array_row));
C=C(order,:);
nAdded=height(C);
nOriginal=nTrain-nAdded;
sourceRows=double(C.output_array_row(:));
trainLabels=double(D.y_train(:));
trainUIDs=string(D.event_uid_train(:));
trainSubjects=string(D.subject_id_train(:));
assert(nOriginal>0 && nAdded>0 && nAdded==D.buildInfo.clinicalNoSpikeAddition.nAdded && ...
    isequal(sourceRows,(nOriginal+1:nTrain).') && all(C.Label==0) && ...
    all(trainLabels(sourceRows)==0) && isequal(trainUIDs(sourceRows),string(C.EventUID(:))) && ...
    isequal(trainSubjects(sourceRows),string(C.Subject(:))), ...
    'The clinical negative rows do not match the appended training rows.');
assert(all(string(D.training_source(sourceRows))=="clinical_mr3_reference_unmatched") && ...
    all(string(D.negative_source_train(sourceRows))=="clinical_mr3_reference_unmatched"), ...
    'All selected rows must be MR3 reference negatives.');
assert(all(isfinite(C.SampleDS) & C.SampleDS>=1) && ...
    isequal(double(C.SampleDS),round(double(C.OnsetSec)*D.FsModel)+1), ...
    'Clinical no-spike model-grid sample indices are invalid.');
rawKey=path_key(C.RawFile);
patientID=string(C.PatientID);
assert(all(~ismissing(rawKey)&strlength(rawKey)>0) && ...
    all(~ismissing(patientID)&strlength(patientID)>0),'Missing clinical recording or patient ID.');
[~,~,rawGroup]=unique(rawKey);
selected=false(nAdded,1);
spaced=false(nAdded,1);
for group=1:max(rawGroup)
    rows=find(rawGroup==group);
    [runSelected,runSpaced]=select_in_recording(C.SampleDS(rows),o.maxPerRun,D.Tmodel);
    selected(rows)=runSelected;
    spaced(rows)=runSpaced;
end
sourceRowsKept=sourceRows(selected);
keepTrain=[(1:nOriginal).';sourceRowsKept];
rowMap=nan(nTrain,1);
rowMap(keepTrain)=(1:numel(keepTrain)).';
selectionReason=repmat("per_recording_cap",nAdded,1);
selectionReason(~spaced)="overlapping_window";
selectionReason(selected)="selected";
selection=table(string(C.EventUID),string(C.PatientID),string(C.RawFile),double(C.SampleDS), ...
    sourceRows,rowMap(sourceRows),selected,selectionReason, ...
    'VariableNames',{'EventUID','PatientID','RawFile','SampleDS','OriginalTrainingRow', ...
    'SelectedTrainingRow','Selected','Reason'});
summary=table(nOriginal,nAdded,nnz(~spaced),nnz(spaced & ~selected),nnz(selected), ...
    nnz(trainLabels(keepTrain)==1),nnz(trainLabels(keepTrain)==0), ...
    'VariableNames',{'OriginalTrain','AvailableMR3Negatives','OverlapExcluded','CapExcluded', ...
    'SelectedMR3Negatives','TrainSpikes','TrainNoSpikes'});
patientCounts=count_groups(string(C.PatientID),selected,'PatientID');
recordingCounts=count_groups(string(C.RawFile),selected,'RawFile');
P=struct('DatasetFile',outFile,'DryRun',logical(o.dryRun),'Summary',summary, ...
    'PatientCounts',patientCounts,'RecordingCounts',recordingCounts,'Selection',selection);
disp(summary);
if o.dryRun, return; end

assert(exist('Step14i_Write_Pooled_Transient_Fold','file')==2, ...
    'Add Step14i_Write_Pooled_Transient_Fold to the MATLAB path.');
assert(usejava('jvm')==1,'A Java-enabled MATLAB session is required to publish the dataset.');
if ~isfolder(outDir), mkdir(outDir); end
stage=[tempname(outDir) '.mat'];
cleanup=onCleanup(@()delete_stage(stage)); %#ok<NASGU>

ledger=split_ledger(D);
trainMask=ledger.SourceSplit==1 & ismember(ledger.SourceRow,keepTrain);
Step14i_Write_Pooled_Transient_Fold(datasetFile,stage,ledger,trainMask, ...
    ledger.SourceSplit==2,ledger.SourceSplit==3);
for field=trainFields
    values=D.(field{1});
    D.(field{1})=values(keepTrain);
end
D.trainSubj=unique(D.subject_id_train,'stable');
D.ClinicalNoSpikeEpochs=remap_epoch_rows(D.ClinicalNoSpikeEpochs,rowMap,selection);
D.ClinicalNoSpikeReviewAudit=remap_epoch_rows(D.ClinicalNoSpikeReviewAudit,rowMap,selection);
D.ClinicalNoSpikeSelection=selection;
D.CombinedSummary.NClinicalMR3ReferenceNoSpikeTrain=nnz(selected);
D.CombinedSummary.NTrain=numel(keepTrain);
D.CombinedSummary.NTrainSpike=summary.TrainSpikes;
D.CombinedSummary.NTrainNoSpike=summary.TrainNoSpikes;
D.buildInfo.clinicalNoSpikeAddition.nAdded=nnz(selected);
D.buildInfo.clinicalNoSpikeSelection=struct('Version','clinical_mr3_cap_nonoverlap_v1', ...
    'SourceDataset',datasetFile,'SourceStamp',stamp,'MaxPerRun',o.maxPerRun, ...
    'MinCenterGapSamples',D.Tmodel,'SourceCount',nAdded,'SelectedCount',nnz(selected));
save(stage,'-struct','D','-append');
saved=matfile(stage);
assert(isequal(size(saved,'X_train'),[numel(keepTrain) D.Cmodel D.Tmodel]) && ...
    isequal(size(saved,'X_val'),[numel(D.y_val) D.Cmodel D.Tmodel]) && ...
    isequal(size(saved,'X_test'),[numel(D.y_test) D.Cmodel D.Tmodel]), ...
    'Output waveform dimensions do not match the selected cohort.');
clear saved
assert(isequal(file_stamp(datasetFile),stamp),'The expanded dataset changed during selection.');
origin=java.io.File(stage);
destination=java.io.File(outFile);
javaMethod('move','java.nio.file.Files',origin.toPath(),destination.toPath(), ...
    javaArray('java.nio.file.CopyOption',0));
fprintf('Saved capped clinical negative training dataset:\n%s\n',outFile);
end

function [selected,spaced] = select_in_recording(sample,maxPerRun,windowSamples)
[centers,order]=sort(sample(:));
spaced=false(size(centers));
last=-Inf;
for j=1:numel(centers)
    if centers(j)-last>=windowSamples
        spaced(order(j))=true;
        last=centers(j);
    end
end
selected=spaced;
ordered=order(spaced(order));
if numel(ordered)>maxPerRun
    keep=ceil(((1:maxPerRun)-0.5)*numel(ordered)/maxPerRun);
    selected(:)=false;
    selected(ordered(keep))=true;
end
end

function ledger=split_ledger(D)
splits={'train','val','test'};
parts=cell(3,1);
for k=1:3
    suffix=splits{k};
    label=double(D.(['y_' suffix])(:));
    subject=string(D.(['subject_id_' suffix])(:));
    uid=string(D.(['event_uid_' suffix])(:));
    n=numel(label);
    parts{k}=table(repmat(k,n,1),(1:n).',subject,label,uid, ...
        'VariableNames',{'SourceSplit','SourceRow','Subject','Label','EventUID'});
end
ledger=vertcat(parts{:});
end

function T=remap_epoch_rows(T,rowMap,selection)
assert(isequal(isfinite(T.output_array_row),logical(T.Keep)), ...
    'Clinical no-spike keep flags disagree with their training row indices.');
kept=find(T.Keep);
old=double(T.output_array_row(kept));
[audited,selRow]=ismember(old,selection.OriginalTrainingRow);
assert(all(audited) && numel(old)==height(selection) && numel(unique(old))==numel(old), ...
    'Clinical no-spike provenance has inconsistent training row indices.');
T.output_array_row(kept)=rowMap(old);
removed=~selection.Selected(selRow);
T.Keep(kept(removed))=false;
T.Reason(kept(removed))=selection.Reason(selRow(removed));
end

function T=count_groups(key,selected,groupName)
[group,~,row]=unique(key);
T=table(group,accumarray(row,1),accumarray(row,double(selected)), ...
    'VariableNames',{groupName,'Available','Selected'});
end

function key=path_key(value)
key=replace(strtrim(string(value)),"\","/");
windows=~cellfun(@isempty,regexp(cellstr(key),'^(?:[A-Za-z]:/|//)','once'));
key(windows)=lower(key(windows));
end

function stamp=file_stamp(path)
info=dir(path);
assert(isscalar(info)&&~info.isdir,'Expected one dataset file: %s',path);
stamp=[info.bytes info.datenum];
end

function delete_stage(path)
if isfile(path), delete(path); end
end
