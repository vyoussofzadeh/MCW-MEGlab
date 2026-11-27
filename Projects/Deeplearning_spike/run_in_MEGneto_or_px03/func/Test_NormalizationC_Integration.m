function Test_NormalizationC_Integration
% MATLAB integration test using synthetic Step1 files; no FieldTrip needed.
root=fullfile(tempdir,['normalizationC_test_' char(java.util.UUID.randomUUID)]);
mkdir(root); owned=true; save(fullfile(root,'normalizationC_test_owner.mat'),'owned');
cleanup=onCleanup(@() cleanup_fixture(root)); %#ok<NASGU>
labels=strings(306,1);
for k=1:102
    labels(k)=sprintf('MEG%03d1',k);
    labels(102+2*k-1)=sprintf('MEG%03d2',k);
    labels(102+2*k)=sprintf('MEG%03d3',k);
end
patients=["alpha_one";"beta_one";"gamma_one";"delta_one"];
bases=patients+"_run01_spont_raw"; records=cell(4,1);
for k=1:4
    rng(k); data=randn(306,4000);
    data(1:102,:)=1e-13*data(1:102,:);
    data(103:end,:)=1e-11*data(103:end,:);
    raw=fullfile(root,sprintf('raw%d.mat',k)); save(raw,'data','labels');
    if k<4, pos=1001; marked=[5;15;0.6]; else, pos=zeros(0,1); marked=zeros(0,1); end
    neg=2001;
    metas=struct('Fs',200,'sample_ds',pos,'rawFile',raw, ...
        'chanLabels',{cellstr(labels)},'acceptMatchToleranceSec',0.05, ...
        'acceptedAnnotationTable',table(marked,'VariableNames',{'onset_sec'}));
    events=zeros(numel(pos),306,306,'single');
    sp=fullfile(root,sprintf('run%d_spike.mat',k)); save(sp,'events','metas');
    metas.sample_ds=neg; events=zeros(1,306,306,'single');
    ns=fullfile(root,sprintf('run%d_nospike.mat',k)); save(ns,'events','metas');
    records{k}=table("Manoj",bases(k),string(sp),string(ns),numel(pos),1, ...
        'VariableNames',{'Rater','Base','SpikeMat','NoSpikeMat','NSpikeSaved','NNoSpikeSaved'});
end
logFile=fullfile(root,'step1.csv'); writetable(vertcat(records{:}),logFile);
subject_id_train=cellstr(patients([1 4]));
subject_id_val=cellstr(patients(2)); subject_id_test=cellstr(patients(3));
splitFile=fullfile(root,'splits.mat');
save(splitFile,'subject_id_train','subject_id_val','subject_id_test');
o=struct('step1LogFile',logFile,'splitDatasetFile',splitFile, ...
    'outFile',fullfile(root,'C.mat'),'runLoader',@fixture_run);
r=Step4c_Build_Manoj_RunTypeRobust_Dataset(o);
D=load(r.outFile); E=D.EventPlan;
assert(height(E)==13 && sum(E.Keep)==10 && sum(E.Source=="manual_added")==6);
assert(numel(D.y_train)==4 && numel(D.y_val)==3 && numel(D.y_test)==3);
assert(sum(D.y_train==0)==2 && sum(D.y_train==1)==2);
assert(any(strcmp(D.subject_id_train,'delta_one'))); % zero-spike patient retained
assert(D.buildInfo.complete && isempty(D.mu) && isempty(D.sig));
assert(strcmp(D.buildInfo.lineNoiseMethod,'notch') && ...
    strcmp(D.preprocessSpec.lineNoiseMethod,'notch') && ...
    isequal(D.preprocessSpec.notchBandHz,[59 61]) && ...
    D.preprocessSpec.notchDesignOrder==2);
P=sortrows(E(E.Keep & E.Split=="train",:),'SplitRow');
assert(isequal(P.Label,D.y_train) && isequal(P.EventUID,D.event_uid_train));
assert(isequal(size(D.X_train),[4 306 151]));
assert(max(abs(median(D.X_train,3)),[],'all')<1e-5);
% Inference-equivalent extraction agrees exactly with the saved dataset row.
row=find(E.Keep,1); run=fixture_run(char(E.RawFile(row)),D.preprocessSpec);
[x,~]=SpikeScout_Epochs_C(run,E.OnsetSec(row));
if E.Split(row)=="train", saved=D.X_train(E.SplitRow(row),:,:);
elseif E.Split(row)=="val", saved=D.X_val(E.SplitRow(row),:,:);
else, saved=D.X_test(E.SplitRow(row),:,:); end
assert(isequal(x,saved));
% The legacy Step4 could omit the negative-only patient completely. Reuse
% the reference assignments and explicitly restore that patient to training.
omittedSplit=fullfile(root,'omitted_zero_spike_patient.mat');
subject_id_train={'alpha_one'}; subject_id_val={'beta_one'}; subject_id_test={'gamma_one'};
save(omittedSplit,'subject_id_train','subject_id_val','subject_id_test');
expect_error(@() SpikeScout_Manoj_EventPlan_C(logFile,omittedSplit,true), ...
    'NormalizationC:Split');
o2=o; o2.splitDatasetFile=omittedSplit; o2.outFile=fullfile(root,'C_explicit_addition.mat');
o2.additionalPatientSplits={'delta_one','train'};
r2=Step4c_Build_Manoj_RunTypeRobust_Dataset(o2); D2=load(r2.outFile);
assert(isequal(D.y_train,D2.y_train) && isequal(D.X_val,D2.X_val) && isequal(D.X_test,D2.X_test));
assert(isequal(D.event_uid_val,D2.event_uid_val) && isequal(D.event_uid_test,D2.event_uid_test));
assert(D2.buildInfo.nExplicitPatientAdditions==1 && ...
    any(D2.PatientSplitAssignments.Subject=="delta_one" & ...
        D2.PatientSplitAssignments.AssignmentSource=="explicit_addition"));
% Re-running cannot overwrite a completed output.
expect_error(@() Step4c_Build_Manoj_RunTypeRobust_Dataset(o),'NormalizationC:Exists');
% Run aliases cannot put one patient in training and validation.
subject_id_train={'alpha_one_run01_raw'};
subject_id_val={'ALPHA_ONE_Run02_raw'}; subject_id_test={'gamma_one'};
badSplit=fullfile(root,'leaked.mat');
save(badSplit,'subject_id_train','subject_id_val','subject_id_test');
expect_error(@() SpikeScout_Manoj_EventPlan_C(logFile,badSplit,true),'NormalizationC:Leakage');
% A log whose event counts no longer match cannot silently select new data.
L=readtable(logFile,'TextType','string'); L.NSpikeSaved(1)=99;
badLog=fullfile(root,'badlog.csv'); writetable(L,badLog);
expect_error(@() SpikeScout_Manoj_EventPlan_C(badLog,splitFile,true),'NormalizationC:LogMismatch');
fprintf('PASS: C manifest, manual additions, zero-spike patients, split leakage, row alignment, QC, inference parity, and no-overwrite checks.\n');
end

function R=fixture_run(rawFile,o)
S=load(rawFile,'data','labels');
assert(isequal(string(o.channelLabels(:)),S.labels));
types=[repmat({'mag'},102,1);repmat({'grad'},204,1)];
good=false(1,size(S.data,2)); good(201:3800)=true;
fitOpts=struct('goodSamples',good);
assert(strcmp(o.lineNoiseMethod,'notch'));
[filtered,notch]=SpikeScout_Notch60_C(S.data,200);
stats=SpikeScout_NormalizationC('fit',filtered,types,fitOpts);
prep=struct('Fs',200,'bpFreq',[1 70],'bpOrder',4,'lineFrequency',60, ...
    'lineNoiseMethod','notch','notchBandHz',notch.bandHz, ...
    'notchDesignOrder',notch.butterDesignOrder, ...
    'edgeGuardSec',1,'minimumCleanSamples',1000,'clipLimit',Inf, ...
    'channelLabels',S.labels,'badChannels',strings(0,1),'excludedIntervalsSec',zeros(0,2));
R=struct('data',filtered,'Fs',200,'channelLabels',S.labels,'channelTypes',{types}, ...
    'goodSamples',good,'normalization',stats,'rawFile',rawFile,'options',prep);
end
function expect_error(fn,id)
got=false; try, fn(); catch ex, got=strcmp(ex.identifier,id); end
assert(got,'Expected error: %s',id);
end
function cleanup_fixture(root)
% Only this test's uniquely named directory under tempdir may be removed.
[parent,name]=fileparts(root);
assert(strcmpi(char(java.io.File(parent).getCanonicalPath), ...
    char(java.io.File(tempdir).getCanonicalPath)) && startsWith(name,'normalizationC_test_') && ...
    isfile(fullfile(root,'normalizationC_test_owner.mat')));
rmdir(root,'s');
end
