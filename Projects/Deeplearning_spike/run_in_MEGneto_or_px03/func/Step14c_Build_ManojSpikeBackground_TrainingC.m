function results = Step14c_Build_ManojSpikeBackground_TrainingC(opts)
% Build a training dataset for Manoj spikes versus sampled unreviewed background.
% Required: manojDatasetFile, evaluationFile, allClinicalMarksFile, outFile.
% dryRun=true by default; guardSec=1, spacingSec=1, seed=20261104.
required = {'manojDatasetFile','evaluationFile','allClinicalMarksFile','outFile'};
assert(all(isfield(opts,required)),'Supply all four input/output paths.');
defaults=struct('dryRun',true,'guardSec',1,'spacingSec',1,'seed',20261104);
f=fieldnames(defaults);
for k=1:numel(f)
    if ~isfield(opts,f{k}),opts.(f{k})=defaults.(f{k});end
end
for k=1:3
    assert(isfile(opts.(required{k})),'Missing input: %s',opts.(required{k}));
end
assert(opts.guardSec>=0 && opts.spacingSec>=0.75,'Invalid background timing options.');
D=load(opts.manojDatasetFile,'buildInfo','normalizationC','preprocessSpec','chanLabels', ...
    'EventPlan','RunRecords','y_train','y_val','y_test', ...
    'subject_id_train','subject_id_val','subject_id_test','base_train', ...
    'event_uid_train','event_uid_val','event_uid_test');
V=load(opts.evaluationFile,'evalInfo','preprocessSpec','chanLabels', ...
    'EvaluationEpochs','y_val','y_test','subject_id_val','subject_id_test');
assert(D.buildInfo.complete && strcmp(D.normalizationC.version,'run_type_robust_v1') && ...
    isequal(D.preprocessSpec.bpFreq,[1 70]) && ...
    strcmp(D.preprocessSpec.lineNoiseMethod,'notch'), ...
    'Use the completed original Manoj 1–70 Hz notch dataset.');
assert(V.evalInfo.complete && V.evalInfo.evaluationOnly && ...
    isequal(D.preprocessSpec.bpFreq,V.preprocessSpec.bpFreq) && ...
    strcmp(D.preprocessSpec.lineNoiseMethod,V.preprocessSpec.lineNoiseMethod) && ...
    isequal(string(D.chanLabels(:)),string(V.chanLabels(:))), ...
    'Evaluation file preprocessing/channel order differs from the Manoj source.');
heldOut=subject_key([V.subject_id_val(:);V.subject_id_test(:)]);
assert(isempty(intersect(subject_key(D.subject_id_train),heldOut)) && ...
    isempty(intersect(subject_key(V.subject_id_val),subject_key(V.subject_id_test))), ...
    'Training and evaluation subjects overlap.');
for split=["val","test"]
    E=sortrows(V.EvaluationEpochs(V.EvaluationEpochs.Split==split & ...
        V.EvaluationEpochs.Label==1,:),'EpochRow');
    sourceRows=find(D.("y_"+split)==1);
    uid=string(D.("event_uid_"+split)(:));
    assert(isequal(E.SourceEpochRow,double(sourceRows(:))) && ...
        isequal(E.EventUID,uid(sourceRows)), ...
        'Held-out positives differ from the original Manoj reference.');
end
P=D.EventPlan;
T=sortrows(P(P.Keep & string(P.Split)=="train" & P.Label==1,:),'SplitRow');
positiveRows=find(D.y_train==1);
assert(isequal(double(T.SplitRow),double(positiveRows(:))) && ...
    isequal(string(T.EventUID),string(D.event_uid_train(positiveRows))), ...
    'Original Manoj positive rows and metadata do not align.');
nSpike=height(T);
assert(nSpike>0,'No Manoj training spikes were found.');
results=struct('outFile',char(opts.outFile),'nTrainSpike',nSpike, ...
    'nTrainBackground',nSpike,'nTrain',2*nSpike, ...
    'nVal',numel(V.y_val),'nTest',numel(V.y_test),'dryRun',opts.dryRun);
fprintf('Training: %d Manoj spikes + %d sampled backgrounds = %d epochs.\n',nSpike,nSpike,2*nSpike);
fprintf('Evaluation reused: %d val | %d test epochs.\n',numel(V.y_val),numel(V.y_test));
fprintf('Manoj training subjects with spikes: %d; without spikes omitted: %d.\n', ...
    numel(unique(T.Subject)),numel(setdiff(unique(string(D.subject_id_train)),unique(string(T.Subject)))));
assert(all(isfile(T.RawFile)),'A Manoj training recording is unavailable.');
if opts.dryRun
    fprintf('Dry run only. No dataset written.\n');
    return
end
ftRoot='/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022';
assert(startsWith(which('ft_read_header'),[ftRoot filesep]) && ...
    startsWith(which('fiff_find_evoked'),[ftRoot filesep]),'Use the clean FieldTrip 2022 setup.');
p=which('SpikeScout_Prepare_Run_C');
assert(~isempty(p) && contains(fileread(p),'channelBatchSize'), ...
    'Install the memory-batched C run reader before extraction.');
A=readtable(opts.allClinicalMarksFile,'TextType','string');
assert(all(ismember({'raw_file','onset_local_seconds'},A.Properties.VariableNames)), ...
    'Expected all_clinical_marks.csv from Step0b.');
clinicalOnsets=str2double(string(A.onset_local_seconds));
working=[char(opts.outFile) '.building.mat'];
assert(~isfile(opts.outFile) && ~isfile(working),'Choose a fresh output filename.');
[ok,msg]=copyfile(opts.evaluationFile,working);
assert(ok,'Could not stage held-out evaluation arrays: %s',msg);
buildInfo=struct('complete',false,'windowSec',[-0.25 0.5]);
save(working,'buildInfo','-append');
source=matfile(opts.manojDatasetFile);
M=matfile(working,'Writable',true);
M.X_train(2*nSpike,306,151)=single(0);
for first=1:64:nSpike
    dest=first:min(first+63,nSpike);
    X=zeros(numel(dest),306,151,'single');
    for j=1:numel(dest)
        X(j,:,:)=source.X_train(T.SplitRow(dest(j)),1:306,1:151);
    end
    M.X_train(dest,1:306,1:151)=X;
end
clear X source
positives=table(repmat("train",nSpike,1),double(T.SplitRow),string(T.EventUID), ...
    string(T.Subject),string(T.Base),string(T.RawFile),double(T.OnsetSec), ...
    'VariableNames',{'Split','SourceEpochRow','EventUID','Subject','Base','RawFile','OnsetSec'});
B=positives([],:);
records=string(cellfun(@(r)r.rawFile,D.RunRecords,'UniformOutput',false));
rawFiles=unique(positives.RawFile,'stable');
rngState=rng;
cleanup=onCleanup(@()rng(rngState));
rng(opts.seed,'twister');
for r=1:numel(rawFiles)
    pos=positives(positives.RawFile==rawFiles(r),:);
    hit=find(records==rawFiles(r));
    assert(isscalar(hit),'Expected one preprocessing record for each Manoj training run.');
    prep=D.RunRecords{hit}.options;
    prep.channelLabels=D.chanLabels;
    assert(isequal(prep.bpFreq,[1 70]) && strcmp(prep.lineNoiseMethod,'notch'), ...
        'A training run has different preprocessing settings.');
    fprintf('Training background run %d/%d, target %d epochs.\n',r,numel(rawFiles),height(pos));
    R=SpikeScout_Prepare_Run_C(char(rawFiles(r)),prep);
    duration=(size(R.data,2)-1)/R.Fs;
    start=prep.edgeGuardSec+0.25+rand*opts.spacingSec;
    centers=(start:opts.spacingSec:duration-prep.edgeGuardSec-0.50)';
    centers=round(centers*200)/200;
    known=[double(P.OnsetSec(string(P.RawFile)==rawFiles(r))); ...
        clinicalOnsets(string(A.raw_file)==rawFiles(r))];
    assert(all(isfinite(known)),'A known mark has invalid onset timing.');
    for j=1:numel(known)
        centers(centers+0.5>=known(j)-opts.guardSec & ...
            centers-0.25<=known(j)+opts.guardSec)=[];
    end
    good=false(numel(centers),1);
    for j=1:numel(centers)
        sample=round(centers(j)*200)+1;
        good(j)=all(R.goodSamples(sample-50:sample+100));
    end
    centers=centers(good);
    assert(numel(centers)>=height(pos), ...
        'Too few eligible backgrounds in %s: need %d, found %d.', ...
        rawFiles(r),height(pos),numel(centers));
    centers=sort(centers(randperm(numel(centers),height(pos))));
    [X,audit]=SpikeScout_Epochs_C(R,centers,[-0.25 0.5]);
    assert(all(audit.Keep),'A selected background failed quality checks.');
    dest=nSpike+height(B)+(1:numel(centers));
    M.X_train(dest,1:306,1:151)=X;
    batch=table(repmat("train",numel(centers),1),nan(numel(centers),1), ...
        "train_background_"+string(opts.seed)+"_"+string(r)+"_"+string(round(centers*200)), ...
        repmat(pos.Subject(1),numel(centers),1),repmat(pos.Base(1),numel(centers),1), ...
        repmat(rawFiles(r),numel(centers),1),centers, ...
        'VariableNames',positives.Properties.VariableNames);
    B=[B;batch];
    clear R X
end
assert(height(B)==nSpike && isequal(size(M,'X_train'),[2*nSpike,306,151]), ...
    'Balanced training arrays are incomplete.');
clear M
TrainingEpochs=[positives;B];
TrainingEpochs.EpochRow=(1:2*nSpike)';
TrainingEpochs.Label=[ones(nSpike,1);zeros(nSpike,1)];
TrainingEpochs.Kind=[repmat("reviewer_spike",nSpike,1);repmat("sampled_background",nSpike,1)];
y_train=TrainingEpochs.Label;
subject_id_train=cellstr(TrainingEpochs.Subject);
base_train=cellstr(TrainingEpochs.Base);
event_uid_train=TrainingEpochs.EventUID;
training_source=[repmat("manoj_reviewer",nSpike,1);repmat("sampled_background",nSpike,1)];
kind_train=cellstr(TrainingEpochs.Kind);
trainSubj=unique(subject_id_train,'stable');
valSubj=unique(V.subject_id_val,'stable');
testSubj=unique(V.subject_id_test,'stable');
SourceEventPlan=D.EventPlan;
RunRecords=D.RunRecords;
normalizationC=D.normalizationC;
preprocessSpec=D.preprocessSpec;
chanLabels=D.chanLabels;
FsModel=200; Fs=200; Cmodel=306; Tmodel=151; tsec=(-50:100)/200;
mu=[];sig=[];
buildInfo=struct('complete',true,'windowSec',[-0.25 0.5], ...
    'sourceManojDataset',char(opts.manojDatasetFile), ...
    'sourceEvaluationFile',char(opts.evaluationFile),'seed',opts.seed, ...
    'guardSec',opts.guardSec,'spacingSec',opts.spacingSec, ...
    'labelDefinition','Manoj reviewer spikes versus sampled unreviewed background');
evalInfo=V.evalInfo;
evalInfo.evaluationOnly=false;
evalInfo.note='Training arrays added; val/test copied unchanged from the separate evaluation benchmark.';
CombinedSummary=table(nSpike,0,2*nSpike,nSpike,nSpike,numel(V.y_val),numel(V.y_test), ...
    'VariableNames',{'NManojTrainSpike','NClinicalTrain','NTrain', ...
    'NTrainSpike','NTrainNoSpike','NVal','NTest'});
save(working,'TrainingEpochs','SourceEventPlan','RunRecords','y_train', ...
    'subject_id_train','base_train','event_uid_train','training_source','kind_train', ...
    'trainSubj','valSubj','testSubj','normalizationC','preprocessSpec','chanLabels', ...
    'FsModel','Fs','Cmodel','Tmodel','tsec','mu','sig','buildInfo','evalInfo','CombinedSummary','-append');
assert(~isfile(opts.outFile),'The final destination appeared during extraction.');
[ok,msg]=movefile(working,opts.outFile);
assert(ok,'Could not finalize the training dataset: %s',msg);
writetable(TrainingEpochs,[char(opts.outFile) '.training_events.csv']);
disp(CombinedSummary)
fprintf('Saved Manoj spike/background TRAINING dataset: %s\n',opts.outFile);
end

function key=subject_key(x)
key=regexprep(lower(strtrim(string(x))),'_run_?\d+.*$','');
key=regexprep(key,'[^a-z0-9]','');
end