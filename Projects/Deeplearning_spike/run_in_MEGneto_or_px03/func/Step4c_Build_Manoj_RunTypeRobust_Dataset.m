function results = Step4c_Build_Manoj_RunTypeRobust_Dataset(in)
% Experiment C: continuous 1-70 Hz filtering, 200 Hz, per-run sensor-type MAD.
% Takes completed runs from an explicit Step1 log, and patient assignments
% from an updated Step4 reference dataset. Never rewrites the reference.
% All reviewed patients are retained, including patients with zero spikes.
if nargin<1, in=struct(); end
o=struct('step1LogFile','','splitDatasetFile','','outFile','', ...
    'ftRoot','/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022', ...
    'includeUnmatchedReviewedSpikes',true,'preprocess',struct(), ...
    'runQC',struct('base',{},'badChannels',{},'excludedIntervalsSec',{}), ...
    'runLoader',@SpikeScout_Prepare_Run_C);
o.additionalPatientSplits=cell(0,2); % explicit assignments for patients omitted by old Step4
% Cell-valued empty struct fields above must remain fields of ONE option set.
if isempty(o), error('NormalizationC:Options','Invalid default options.'); end
f=fieldnames(in);
for k=1:numel(f)
    assert(isfield(o,f{k}),'NormalizationC:Options','Unknown builder option: %s',f{k});
    o.(f{k})=in.(f{k});
end
assert(isfile(o.step1LogFile) && isfile(o.splitDatasetFile), ...
    'NormalizationC:Inputs','Specify step1LogFile and the updated splitDatasetFile.');
if ~isfield(o.preprocess,'lineNoiseMethod') || isempty(o.preprocess.lineNoiseMethod)
    if ~isfield(o.preprocess,'lineFrequency') || isequal(o.preprocess.lineFrequency,60)
        o.preprocess.lineNoiseMethod='notch';
    elseif isequal(o.preprocess.lineFrequency,0)
        o.preprocess.lineNoiseMethod='none';
    else
        o.preprocess.lineNoiseMethod='dft';
    end
end
lineNoiseMethod=char(o.preprocess.lineNoiseMethod);
assert(any(strcmp(lineNoiseMethod,{'notch','dft','none'})), ...
    'NormalizationC:Options','lineNoiseMethod must be notch, dft, or none.');
versionTag='';
if strcmp(lineNoiseMethod,'notch'), versionTag='_notch59_61'; end
if isempty(o.outFile)
    o.outFile=fullfile(fileparts(o.splitDatasetFile), ...
        ['dataset_Manoj_RunTypeRobust_bp1_70' versionTag '_' datestr(now,'yyyymmdd_HHMMSS') '.mat']);
end
working=[char(o.outFile) '.building.mat'];
assert(~isfile(o.outFile) && ~isfile(working), ...
    'NormalizationC:Exists','Output/build file exists. Choose a fresh outFile.');
[EventPlan,chanLabels,splitAudit]=SpikeScout_Manoj_EventPlan_C(o.step1LogFile, ...
    o.splitDatasetFile,o.includeUnmatchedReviewedSpikes,o.additionalPatientSplits);
PatientSplitAssignments=table(string(splitAudit.Subject),string(splitAudit.Split), ...
    string(splitAudit.AssignmentSource), ...
    'VariableNames',{'Subject','Split','AssignmentSource'});
added=PatientSplitAssignments.AssignmentSource=="explicit_addition";
if any(added)
    fprintf('Explicit additions to the reference patient assignments:\n');
    disp(PatientSplitAssignments(added,:));
end
fprintf('Planned: %d epochs | %d patients | %d runs | %d manual additions\n', ...
    height(EventPlan),numel(unique(EventPlan.Subject)),numel(unique(EventPlan.Base)), ...
    sum(EventPlan.Source=="manual_added"));
if isequal(o.runLoader,@SpikeScout_Prepare_Run_C) && exist('ft_preprocessing','file')~=2
    assert(isfolder(o.ftRoot),'NormalizationC:FieldTrip','FieldTrip folder not found.');
    addpath(o.ftRoot); ft_defaults;
end
if strcmp(lineNoiseMethod,'notch')
    assert(exist('SpikeScout_Notch60_C','file')==2, ...
        'NormalizationC:Preprocessing','Add SpikeScout_Notch60_C.m to the MATLAB path.');
    fprintf('Line cleanup: 59-61 Hz notch after resampling and before run scaling.\n');
end
parent=fileparts(o.outFile); if ~isempty(parent) && ~isfolder(parent), mkdir(parent); end
buildInfo=struct('complete',false,'experiment','C_run_type_robust_v1', ...
    'lineNoiseMethod',lineNoiseMethod);
save(working,'buildInfo','-v7.3'); m=matfile(working,'Writable',true);
EventPlan.Keep=false(height(EventPlan),1); EventPlan.Reason=strings(height(EventPlan),1);
EventPlan.SplitRow=nan(height(EventPlan),1);
bases=unique(EventPlan.Base,'stable'); RunRecords=cell(numel(bases),1);
summaryRows=cell(numel(bases),10);
counter=struct('train',0,'val',0,'test',0);
for k=1:numel(bases)
    rows=find(EventPlan.Base==bases(k));
    prep=o.preprocess; prep.channelLabels=chanLabels;
    if ~isempty(o.runQC)
        hit=find(strcmpi(string({o.runQC.base}),bases(k)));
        assert(numel(hit)<=1,'NormalizationC:QC','Duplicate QC entries for a run.');
        if ~isempty(hit)
            prep.badChannels=o.runQC(hit).badChannels;
            prep.excludedIntervalsSec=o.runQC(hit).excludedIntervalsSec;
        end
    end
    fprintf('Run %d/%d: %s\n',k,numel(bases),bases(k));
    R=o.runLoader(char(EventPlan.RawFile(rows(1))),prep);
    assert(isfield(R.options,'lineNoiseMethod') && strcmp(R.options.lineNoiseMethod,lineNoiseMethod), ...
        'NormalizationC:Preprocessing','Prepared run does not use the requested line-noise method.');
    assert(isequal(regexprep(upper(string(R.channelLabels(:))),'\s+',''), ...
        regexprep(upper(chanLabels),'\s+','')), ...
        'NormalizationC:Channels','Prepared run changed the channel order.');
    [X,A]=SpikeScout_Epochs_C(R,EventPlan.OnsetSec(rows));
    EventPlan.Keep(rows)=A.Keep; EventPlan.Reason(rows)=A.Reason;
    role=char(EventPlan.Split(rows(1))); count=size(X,1);
    ix=counter.(role)+(1:count); counter.(role)=counter.(role)+count;
    EventPlan.SplitRow(rows(A.Keep))=ix(:);
    if count>0
        switch role
            case 'train', m.X_train(ix,1:306,1:151)=X;
            case 'val', m.X_val(ix,1:306,1:151)=X;
            case 'test', m.X_test(ix,1:306,1:151)=X;
        end
    end
    RunRecords{k}=rmfield(R,{'data','goodSamples'});
    keptRows=rows(A.Keep);
    summaryRows(k,:)={char(bases(k)),role,numel(rows),count, ...
        sum(EventPlan.Label(keptRows)==1),sum(EventPlan.Label(keptRows)==0), ...
        sum(EventPlan.Source(rows)=="manual_added"),sum(~A.Keep), ...
        R.normalization.scaleMag,R.normalization.scaleGrad};
    fprintf('  mag scale %.6g | grad scale %.6g | kept %d / %d\n', ...
        R.normalization.scaleMag,R.normalization.scaleGrad,count,numel(rows));
    clear R X
end
D=struct(); roles=["train","val","test"];
for role=roles
    P=EventPlan(EventPlan.Keep & EventPlan.Split==role,:);
    P=sortrows(P,'SplitRow');
    assert(~isempty(P) && numel(unique(P.Label))==2, ...
        'NormalizationC:Classes','Each split must retain both labels after QC: %s',role);
    D.(['y_' char(role)])=P.Label;
    D.(['subject_id_' char(role)])=cellstr(P.Subject);
    D.(['base_' char(role)])=cellstr(P.Base);
    D.(['event_uid_' char(role)])=P.EventUID;
end
D.EventPlan=EventPlan; D.RunRecords=RunRecords;
D.PatientSplitAssignments=PatientSplitAssignments;
D.RunSummary=cell2table(summaryRows,'VariableNames', ...
    {'Base','Split','N_planned','N_saved','N_spike_saved','N_nospike_saved', ...
    'N_manual_added','N_excluded_QC','ScaleMag','ScaleGrad'});
D.chanLabels=cellstr(chanLabels); D.Fs=200; D.FsModel=200; D.Cmodel=306; D.Tmodel=151;
D.tsec=(-50:100)/200;
% Empty legacy fields are deliberate: no fixed per-channel normalization exists.
D.mu=[]; D.sig=[];
D.normalizationC=struct('version','run_type_robust_v1', ...
    'estimator','median_of_good_channel_normal_consistent_MADs', ...
    'centering','per_channel_epoch_median','scales','recomputed_per_incoming_run', ...
    'requiredPredictor','SpikeScout_Predict_Run_C');
D.preprocessSpec=RunRecords{1}.options;
D.preprocessSpec.badChannels=strings(0,1);
D.preprocessSpec.excludedIntervalsSec=zeros(0,2);
D.consensus=struct('raters',{{'Manoj'}},'crossReviewerPolicy', ...
    'Manoj reviewed positives including manual additions; negatives are rejected candidates');
D.Tsummary=table(height(EventPlan),sum(EventPlan.Keep),sum(~EventPlan.Keep), ...
    sum(EventPlan.Source=="manual_added"),counter.train,counter.val,counter.test, ...
    'VariableNames',{'N_planned','N_saved','N_excluded_QC','N_manual_added','N_train','N_val','N_test'});
D.Tsummary.N_spike_saved=sum(EventPlan.Keep & EventPlan.Label==1);
D.Tsummary.N_nospike_saved=sum(EventPlan.Keep & EventPlan.Label==0);
D.Tsummary.N_patients_saved=numel(unique(EventPlan.Subject(EventPlan.Keep)));
buildInfo.complete=true; buildInfo.created=datestr(now,30);
buildInfo.step1LogFile=o.step1LogFile; buildInfo.splitDatasetFile=o.splitDatasetFile;
buildInfo.windowSec=[-0.250 0.500]; buildInfo.patientSplitPreserved=true;
buildInfo.nExplicitPatientAdditions=sum(added);
buildInfo.note='Raw runs are re-extracted; reference normalized X arrays are never reused.';
D.buildInfo=buildInfo; D.builderOptions=o;
save(working,'-struct','D','-append'); clear m
assert(~isfile(o.outFile),'NormalizationC:Exists','Output appeared during build; refusing to replace it.');
[ok,msg]=movefile(working,o.outFile); assert(ok,'NormalizationC:Save','%s',msg);
[folder,name]=fileparts(o.outFile);
writetable(EventPlan,fullfile(folder,[name '_event_audit.csv']));
writetable(D.RunSummary,fullfile(folder,[name '_run_summary.csv']));
writetable(PatientSplitAssignments,fullfile(folder,[name '_patient_splits.csv']));
disp(D.Tsummary);
results=struct('outFile',o.outFile,'summary',D.Tsummary,'preprocessSpec',D.preprocessSpec);
fprintf('Saved experiment C dataset: %s\n',o.outFile);
end
