function outputs = Step8i_Convert_Legacy_Annotations(annotationDir, outputDir, modelFile, datasetFile, opts)
% Convert legacy Anot.T_tint expert annotations to Step9-compatible tables.
%
% Expert annotations are trusted positive labels. Optional pre-spike
% background examples are unreviewed, low-weight negatives used for training
% only. Splits are assigned by subject to prevent leakage.
%
% Example:
% opts.pathMapFrom = {'/MEG_data/'};
% opts.pathMapTo   = {'/data/MEG/'};
% opts.valSubjects  = ["Last_First"];
% opts.testSubjects = ["Other_Patient"];
% opts.includeBackground = true;
% opts.createEpochs = true;
% out = Step8i_Convert_Legacy_Annotations(annotDir,outDir,model,dataset,opts);

if nargin < 5 || isempty(opts), opts = struct(); end
opts = defaults(opts);
if ~isfolder(annotationDir), error('Missing annotation directory:\n%s',annotationDir); end
if ~isfolder(outputDir), mkdir(outputDir); end

FsModel = get_model_fs(datasetFile, opts);
valSubjects = string(opts.valSubjects(:));
testSubjects = string(opts.testSubjects(:));
valSubjects(valSubjects=="") = [];
testSubjects(testSubjects=="") = [];
if ~isempty(intersect(lower(valSubjects),lower(testSubjects)))
    error('A subject cannot occur in both validation and test lists.');
end

L = dir(fullfile(annotationDir,'**','*.mat'));
if isempty(L), error('No MAT files found under:\n%s',annotationDir); end

rawFile={}; eventTimeSec=[]; eventSampleLocal=[]; trainLabel=[];
trainWeight=[]; labelSource={}; expertGroundTruth=[]; subjectId={};
runId={}; split={}; annotationFile={}; annotationRow=[];
isUnreviewedBackground=[];
skipFile={}; skipReason={}; skipDetail={};

fprintf('\nLegacy annotation conversion | files=%d | model Fs=%.3f Hz\n',numel(L),FsModel);
for ii=1:numel(L)
    af=fullfile(L(ii).folder,L(ii).name);
    try
        S=load(af,'Anot');
    catch ME
        [skipFile,skipReason,skipDetail]=add_skip(skipFile,skipReason,skipDetail,af,'load_error',ME.message);
        continue
    end
    if ~isfield(S,'Anot') || ~isstruct(S.Anot)
        [skipFile,skipReason,skipDetail]=add_skip(skipFile,skipReason,skipDetail,af,'missing_Anot','');
        continue
    end
    A=S.Anot;
    if ~isfield(A,'filename') || isempty(A.filename) || ...
            ~isfield(A,'T_tint') || isempty(A.T_tint) || ~isnumeric(A.T_tint)
        [skipFile,skipReason,skipDetail]=add_skip(skipFile,skipReason,skipDetail,af,'missing_fields','filename or T_tint');
        continue
    end
    
    rf=map_path(string(A.filename),opts.pathMapFrom,opts.pathMapTo);
    if opts.requireRawFile && ~isfile(rf)
        [skipFile,skipReason,skipDetail]=add_skip(skipFile,skipReason,skipDetail,af,'missing_raw',rf);
        continue
    end
    [sid,rid]=ids(A,L(ii).name);
    sp=subject_split(sid,valSubjects,testSubjects);
    tt=double(A.T_tint);
    if isvector(tt), tt=tt(:); end
    t=annotation_times(tt,opts.timeMode)+opts.eventTimeOffsetSec;
    good=isfinite(t) & t>=0;
    if size(tt,2)>=2
        good=good & isfinite(tt(:,2)-tt(:,1)) & ...
            (tt(:,2)-tt(:,1)>=opts.minIntervalSec);
    end
    sourceRows=find(good); t=t(good);
    if isempty(t)
        [skipFile,skipReason,skipDetail]=add_skip(skipFile,skipReason,skipDetail,af,'no_valid_events','');
        continue
    end
    
    for jj=1:numel(t)
        te=t(jj);
        rawFile{end+1,1}=char(rf); eventTimeSec(end+1,1)=te;
        eventSampleLocal(end+1,1)=round(te*FsModel)+1;
        trainLabel(end+1,1)=1; trainWeight(end+1,1)=opts.spikeWeight;
        labelSource{end+1,1}='legacy-expert-spike'; expertGroundTruth(end+1,1)=true;
        subjectId{end+1,1}=char(sid); runId{end+1,1}=char(rid);
        split{end+1,1}=char(sp); annotationFile{end+1,1}=af;
        annotationRow(end+1,1)=sourceRows(jj); isUnreviewedBackground(end+1,1)=false;
    end
    
    % These negatives are not expert ground truth and never enter val/test.
    if opts.includeBackground && sp=="train"
        for jj=1:numel(t)
            tb=t(jj)+opts.backgroundOffsetSec;
            if tb<=opts.minimumEventTimeSec || min(abs(t-tb))<opts.backgroundExclusionSec
                continue
            end
            rawFile{end+1,1}=char(rf); eventTimeSec(end+1,1)=tb;
            eventSampleLocal(end+1,1)=round(tb*FsModel)+1;
            trainLabel(end+1,1)=0; trainWeight(end+1,1)=opts.backgroundWeight;
            labelSource{end+1,1}='legacy-background-unreviewed'; expertGroundTruth(end+1,1)=false;
            subjectId{end+1,1}=char(sid); runId{end+1,1}=char(rid);
            split{end+1,1}=char(sp); annotationFile{end+1,1}=af;
            annotationRow(end+1,1)=sourceRows(jj); isUnreviewedBackground(end+1,1)=true;
        end
    end
    
end

if isempty(trainLabel), error('No usable annotation events were found.'); end
Tall=table(string(rawFile),eventTimeSec,eventSampleLocal,trainLabel,trainWeight,...
    string(labelSource),logical(expertGroundTruth),string(subjectId),string(runId),...
    string(split),string(annotationFile),annotationRow,logical(isUnreviewedBackground),...
    'VariableNames',{'rawFile','eventTimeSec','eventSampleLocal','trainLabel',...
    'trainWeight','labelSource','expertGroundTruth','subjectId','runId','split',...
    'annotationFile','annotationRow','isUnreviewedBackground'});

% Deduplicate nearby annotations within a recording and class.
tol=max(1,round(opts.dedupToleranceSec*FsModel));
key=Tall.rawFile+"|"+string(Tall.trainLabel)+"|"+string(round(Tall.eventSampleLocal/tol));
[~,ia]=unique(key,'stable'); nDuplicates=height(Tall)-numel(ia);
Tall=Tall(sort(ia),:);
Tall.useForTraining=Tall.split=="train";

Tskip=table(string(skipFile),string(skipReason),string(skipDetail),...
    'VariableNames',{'annotationFile','reason','detail'});
base=fullfile(outputDir,'legacy_expert_annotations');
outputs.allCsv=[base '_all.csv'];
outputs.trainCsv=[base '_train.csv'];
outputs.validationCsv=[base '_validation.csv'];
outputs.testCsv=[base '_locked_test.csv'];
outputs.skipCsv=[base '_skipped.csv'];
outputs.auditMat=[base '_audit.mat'];
writetable(Tall,outputs.allCsv);
writetable(Tall(Tall.split=="train",:),outputs.trainCsv);
writetable(Tall(Tall.split=="validation",:),outputs.validationCsv);
writetable(Tall(Tall.split=="test",:),outputs.testCsv);
writetable(Tskip,outputs.skipCsv);
save(outputs.auditMat,'Tall','Tskip','opts','FsModel','modelFile','datasetFile',...
    'annotationDir','nDuplicates','-v7.3');

fprintf('Retained=%d | duplicate=%d | skipped files=%d\n',height(Tall),nDuplicates,height(Tskip));
summary_line(Tall,"train"); summary_line(Tall,"validation"); summary_line(Tall,"test");
if isempty(testSubjects)
    warning('No testSubjects supplied: all non-validation subjects were assigned to training.');
end
fprintf(['Test negatives are included only if separately expert-reviewed negatives are later merged.\n' ...
    'The legacy locked-test table currently estimates sensitivity, not specificity.\n']);

outputs.epochFiles=struct();
if opts.createEpochs
    if exist('Step9_Create_Balanced_Feedback_Epochs_From_Table','file')~=2
        error('Step9_Create_Balanced_Feedback_Epochs_From_Table is not on path.');
    end
    if isempty(modelFile)||~isfile(modelFile)||isempty(datasetFile)||~isfile(datasetFile)
        error('Valid modelFile and datasetFile are required to create epochs.');
    end
    names=["train","validation","test"];
    csv={outputs.trainCsv,outputs.validationCsv,outputs.testCsv};
    for kk=1:3
        if ~any(Tall.split==names(kk)), continue; end
        ef=[base '_' char(names(kk)) '_epochs.mat'];
        Step9_Create_Balanced_Feedback_Epochs_From_Table(csv{kk},outputDir,...
            modelFile,datasetFile,ef);
        outputs.epochFiles.(char(names(kk)))=ef;
    end
end
fprintf('Saved outputs:\n%s\n',outputDir);
end

function o=defaults(o)
o=setdef(o,'modelFs',[]); o=setdef(o,'timeMode','start');
o=setdef(o,'eventTimeOffsetSec',0); o=setdef(o,'minIntervalSec',0.20);
o=setdef(o,'spikeWeight',0.50); o=setdef(o,'includeBackground',false);
o=setdef(o,'backgroundOffsetSec',-1.80); o=setdef(o,'backgroundWeight',0.10);
o=setdef(o,'backgroundExclusionSec',1.0); o=setdef(o,'minimumEventTimeSec',1.0);
o=setdef(o,'dedupToleranceSec',0.05); o=setdef(o,'pathMapFrom',{});
o=setdef(o,'pathMapTo',{}); o=setdef(o,'valSubjects',strings(0,1));
o=setdef(o,'testSubjects',strings(0,1)); o=setdef(o,'requireRawFile',true);
o=setdef(o,'createEpochs',false);
if numel(o.pathMapFrom)~=numel(o.pathMapTo), error('Path-map lists must match.'); end
if ~ismember(lower(string(o.timeMode)),["start","center","end"])
    error('timeMode must be start, center, or end.');
end
end
function s=setdef(s,n,v), if ~isfield(s,n)||isempty(s.(n)),s.(n)=v;end, end

function Fs=get_model_fs(df,o)
if ~isempty(o.modelFs), Fs=double(o.modelFs); return; end
if isempty(df)||~isfile(df), error('Provide datasetFile or opts.modelFs.'); end
W=whos('-file',df); n={W.name};
if ismember('Fs',n), S=load(df,'Fs'); Fs=double(S.Fs);
elseif ismember('FsModel',n), S=load(df,'FsModel'); Fs=double(S.FsModel);
elseif ismember('dataset',n), S=load(df,'dataset'); Fs=double(S.dataset.Fs);
else, error('Cannot determine model sampling rate.'); end
if ~isscalar(Fs)||~isfinite(Fs)||Fs<=0, error('Invalid model sampling rate.'); end
end

function p=map_path(p,from,to)
p=replace(string(p),"\","/");
for k=1:numel(from)
    f=replace(string(from{k}),"\","/"); t=replace(string(to{k}),"\","/");
    if startsWith(p,f), p=t+extractAfter(p,strlength(f)); return; end
end
end
function [sid,rid]=ids(A,n)
if isfield(A,'sname')&&~isempty(A.sname), rid=string(A.sname);
else, [~,b]=fileparts(n); rid=string(b); end
sid=regexprep(rid,'_(run|Run|RUN)[-_]?\d+.*$','');
if sid==rid
    z=split(rid,'_'); if numel(z)>=2, sid=z(1)+"_"+z(2); end
end
end
function s=subject_split(id,val,test)
if any(strcmpi(id,test)),s="test";elseif any(strcmpi(id,val)),s="validation";else,s="train";end
end
function t=annotation_times(x,m)
switch lower(string(m))
    case "start",t=x(:,1);
    case "center",if size(x,2)<2,error('center requires two T_tint columns.');end,t=mean(x(:,1:2),2);
    case "end",if size(x,2)<2,error('end requires two T_tint columns.');end,t=x(:,2);
end
end
function [f,r,d]=add_skip(f,r,d,file,reason,detail)
f{end+1,1}=char(file);r{end+1,1}=char(reason);d{end+1,1}=char(detail);
end
function summary_line(T,s)
m=T.split==s;
fprintf('%-10s subjects=%d rows=%d spike=%d no-spike=%d weights=%.1f/%.1f\n',...
    char(s),numel(unique(T.subjectId(m))),sum(m),sum(m&T.trainLabel==1),...
    sum(m&T.trainLabel==0),sum(T.trainWeight(m&T.trainLabel==1)),...
    sum(T.trainWeight(m&T.trainLabel==0)));
end
