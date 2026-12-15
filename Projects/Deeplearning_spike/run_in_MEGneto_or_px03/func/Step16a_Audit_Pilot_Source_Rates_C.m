function R = Step16a_Audit_Pilot_Source_Rates_C(datasetFile,headerMode)
% Read-only inventory of source FIFs for a matched 200/250 Hz subject pilot.
% headerMode: "missing" (default), "all", or "metadata" (no header reads).
% Counts refer to saved labels and exact recorded paths on this host.

if nargin<2 || isempty(headerMode), headerMode="missing"; end
headerMode=string(headerMode);
assert(isscalar(headerMode) && ismember(headerMode,["missing","all","metadata"]), ...
    'Step16a:HeaderMode','Use missing, all, or metadata for headerMode.');
assert(isfile(datasetFile),'Step16a:Dataset','Dataset MAT unavailable.');
splitNames={'train','val','test'};
tableNames={'EventPlan','ClinicalEpochs','ClinicalNoSpikeEpochs','ClinicalBackgroundEpochs'};
present=who('-file',datasetFile);
required={'buildInfo','FsModel','EventPlan','ClinicalEpochs','ClinicalNoSpikeEpochs'};
assert(all(ismember(required,present)),'Step16a:Dataset', ...
    'Use the completed combined dataset with saved Manoj, clinical and MR3 provenance.');
D=load(datasetFile,required{:});
assert(D.buildInfo.complete && D.FsModel==200,'Step16a:Dataset', ...
    'Expected a completed 200 Hz combined dataset.');
parts=cell(numel(splitNames),1);
for k=1:numel(splitNames)
    split=splitNames{k};
    fields={['event_uid_' split],['subject_id_' split],['y_' split]};
    assert(all(ismember(fields,present)),'Step16a:Dataset','Missing %s IDs or labels.',split);
    S=load(datasetFile,fields{:});
    uid=as_text(S.(fields{1}));
    subject=subject_key(S.(fields{2}));
    label=double(S.(fields{3}));
    assert(numel(uid)==numel(subject) && numel(uid)==numel(label) && ...
        all(ismember(label(:),[0 1])) && all(strlength(subject)>0), ...
        'Step16a:Ledger','Invalid saved %s metadata.',split);
    parts{k}=table(uid,subject,label(:),repmat(string(split),numel(uid),1), ...
        'VariableNames',{'EventUID','Subject','Label','Split'});
end
Events=vertcat(parts{:});
assert(~isempty(Events) && unique_ids(Events.EventUID),'Step16a:Ledger', ...
    'The saved ledger must have nonempty, unique event UIDs.');

sources=["Manoj","Clinical marked","Clinical reference-negative","Clinical background"];
P=cell(numel(tableNames),1);
for k=1:numel(tableNames)
    name=tableNames{k};
    if ~ismember(name,present), continue; end
    if ~isfield(D,name)
        extra=load(datasetFile,name);
        D.(name)=extra.(name);
    end
    P{k}=provenance(D.(name),name,sources(k));
end
Rows=vertcat(P{~cellfun(@isempty,P)});
assert(~isempty(Rows) && unique_ids(Rows.EventUID),'Step16a:Provenance', ...
    'Kept source event UIDs must be nonempty and unique.');
[joined,row]=ismember(Events.EventUID,Rows.EventUID);
match=Rows(row(joined),:);
assert(isequal(Events.Subject(joined),match.Subject) && ...
    isequal(Events.Label(joined),match.Label),'Step16a:Provenance', ...
    'A kept exact UID matched different saved patient IDs or labels.');
Events.Source=repmat("Unmatched provenance",height(Events),1);
Events.RawFile=strings(height(Events),1);
Events.Source(joined)=match.Source;
Events.RawFile(joined)=match.RawFile;
Events.OnsetSec=nan(height(Events),1);
Events.OnsetSec(joined)=match.OnsetSec;
knownPath=joined & strlength(Events.RawFile)>0;
[files,~,fileGroup]=unique(Events.RawFile(knownPath),'stable');

g=zeros(height(Events),1);
g(knownPath)=fileGroup;
rawAvailable=isfile(files);
nativeHz=nan(numel(files),1);
rateSource=repmat("unknown",numel(files),1);
headerError=strings(numel(files),1);
headerAvailable=exist('ft_read_header','file')~=0;
rateFromEvents=nan(height(Events),1);
rateFromEvents(joined)=match.RateMetadataHz;
fileSubject=strings(numel(files),1);
for k=1:numel(files)
    idx=g==k;
    subject=unique(Events.Subject(idx));
    assert(isscalar(subject),'Step16a:Recording','One FIF has multiple saved patient IDs.');
    fileSubject(k)=subject;
    f=rateFromEvents(idx);
    rates=unique(f(isfinite(f) & f>0));
    if isscalar(rates)
        nativeHz(k)=rates;
        rateSource(k)="saved_metadata";
    elseif numel(rates)>1
        rateSource(k)="conflicting_metadata";
    end
    needsHeader=headerMode=="all" || (headerMode=="missing" && isnan(nativeHz(k)));
    if ~rawAvailable(k) || ~needsHeader || ~headerAvailable, continue; end
    try
        h=ft_read_header(char(files(k)));
        validateattributes(h.Fs,{'numeric'},{'scalar','real','finite','positive'});
        nativeHz(k)=double(h.Fs);
        rateSource(k)="header";
    catch ME
        nativeHz(k)=NaN;
        rateSource(k)="header_failed";
        headerError(k)=string(ME.message);
    end
end
RateStatus=repmat("rate_unknown",numel(files),1);
RateStatus(rawAvailable & nativeHz<250)="below_250";
RateStatus(rawAvailable & nativeHz>=250)="at_least_250";
RateStatus(~rawAvailable)="file_missing";
RecordingWindows=zeros(numel(files),1);
if ~isempty(files)
    RecordingWindows=accumarray(fileGroup,1,[numel(files) 1]);
end
Recordings=table(files,fileSubject,rawAvailable,nativeHz,rateSource,RateStatus, ...
    RecordingWindows,headerError,'VariableNames',{'RawFile','Subject','RawAvailable', ...
    'NativeHz','RateSource','RateStatus','Windows','HeaderError'});
Events.NativeHz=nan(height(Events),1);
Events.RateStatus=repmat("no_source_path",height(Events),1);
Events.RateStatus(~joined)="unmatched_provenance";
Events.NativeHz(knownPath)=nativeHz(fileGroup);
Events.RateStatus(knownPath)=RateStatus(fileGroup);
Events.Eligible250=Events.RateStatus=="at_least_250";

[g,Subject]=findgroups(Events.Subject);
N=numel(Subject);
count=@(condition) accumarray(g,double(condition),[N 1]);
MarkedWindows=count(Events.Label==1);
ReferenceNegativeWindows=count(Events.Label==0);
Marked250=count(Events.Label==1 & Events.Eligible250);
ReferenceNegative250=count(Events.Label==0 & Events.Eligible250);
hasManoj=count(Events.Source=="Manoj")>0;
hasClinical=count(startsWith(Events.Source,"Clinical"))>0;
Cohort=repmat("Unknown",N,1);
Cohort(hasManoj)="Manoj";
Cohort(hasClinical)="Clinical";
Cohort(hasManoj & hasClinical)="Both";
BothClasses250=Marked250>0 & ReferenceNegative250>0;
Subjects=table(Subject,Cohort,MarkedWindows,ReferenceNegativeWindows, ...
    Marked250,ReferenceNegative250,BothClasses250);

[cohortGroup,Cohort]=findgroups(Cohort);
Cohorts=table(Cohort,splitapply(@numel,Subject,cohortGroup), ...
    splitapply(@sum,Marked250,cohortGroup),splitapply(@sum,ReferenceNegative250,cohortGroup), ...
    splitapply(@sum,BothClasses250,cohortGroup),'VariableNames', ...
    {'Cohort','Subjects','Marked250','ReferenceNegative250','SubjectsBothClasses250'});
Events.RateHz=rate_text(Events.NativeHz);
Recordings.RateHz=rate_text(Recordings.NativeHz);
BySource=groupsummary(Events,{'Source','Label','RateStatus','RateHz'});
ByRate=groupsummary(Recordings,{'RateHz','RateStatus','RateSource'});
Summary=table(height(Subjects),height(Events),nnz(joined),height(Rows)-nnz(joined), ...
    nnz(~joined),height(Recordings),nnz(rawAvailable),nnz(Events.Eligible250), ...
    nnz(BothClasses250),120,max(0,120-nnz(BothClasses250)),headerAvailable, ...
    'VariableNames',{'Subjects','Windows','ExactUIDMatches','KeptProvenanceOutsideDataset', ...
    'UnmatchedWindows','Recordings','AccessibleRecordings','Windows250', ...
    'SubjectsBothClasses250','TargetSubjects','SubjectsShortOfTarget','HeaderReaderAvailable'});
R=struct('Summary',Summary,'Cohorts',Cohorts,'BySource',BySource,'ByRate',ByRate, ...
    'Subjects',Subjects,'Recordings',Recordings,'Events',Events,'HeaderMode',headerMode);
disp(Summary)
disp(Cohorts)
if ~headerAvailable && headerMode~="metadata"
    warning('Step16a:FieldTrip','FieldTrip is unavailable. Counts use documented native rates only.');
end
end

function T=provenance(S,name,source)
cols={'EventUID','Subject','RawFile','OnsetSec'};
if strcmp(name,'ClinicalEpochs')
    cols={'event_uid','subject_key','raw_file','onset_local_seconds'};
end
assert(istable(S) && all(ismember([{'Keep'},cols],S.Properties.VariableNames)) && ...
    all(ismember(S.Keep(:),[0 1])),'Step16a:Provenance','Unexpected %s schema.',name);
S=S(logical(S.Keep),:);
if ismember('Label',S.Properties.VariableNames)
    label=double(S.Label(:));
elseif strcmp(name,'ClinicalEpochs')
    label=ones(height(S),1);
else
    label=zeros(height(S),1);
end
if strcmp(name,'EventPlan')
    assert(ismember('Label',S.Properties.VariableNames),'Step16a:Provenance','EventPlan has no labels.');
end
rate=nan(height(S),1);
if ismember('native_sfreq',S.Properties.VariableNames)
    rate=str2double(to_text(S.native_sfreq));
end
onset=double(S.(cols{4}));
T=table(as_text(S.(cols{1})),subject_key(S.(cols{2})),to_text(S.(cols{3})), ...
    onset(:),label,rate,repmat(source,height(S),1), ...
    'VariableNames',{'EventUID','Subject','RawFile','OnsetSec','Label','RateMetadataHz','Source'});
end

function tf=unique_ids(uid)
tf=all(strlength(strtrim(uid))>0) && numel(unique(uid))==numel(uid);
end

function key=subject_key(x)
key=regexprep(lower(to_text(x)),'_run_?\d+.*$','');
key=regexprep(key,'[^a-z0-9]','');
end

function value=to_text(x)
value=strtrim(as_text(x));
end

function value=as_text(x)
value=string(x);
value=value(:);
value(ismissing(value))="";
end

function rate=rate_text(value)
rate=string(value);
rate(isnan(value))="unknown";
end
