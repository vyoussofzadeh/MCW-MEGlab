function [E, channelLabels, splitAudit] = SpikeScout_Manoj_EventPlan_C(step1LogFile, splitDatasetFile, includeManual, additionalPatientSplits)
% Read only the completed-run files named in an EXPLICIT Step1 log.
% Keep candidate labels, optionally adding unmatched reviewed spikes.
if nargin<3, includeManual=true; end
if nargin<4, additionalPatientSplits=cell(0,2); end
L=readtable(step1LogFile,'TextType','string');
need={'Rater','Base','SpikeMat','NoSpikeMat','NSpikeSaved','NNoSpikeSaved'};
assert(all(ismember(need,L.Properties.VariableNames)), ...
    'NormalizationC:Log','Not a candidate_annotation_step1_log CSV.');
L=L(strcmpi(strtrim(string(L.Rater)),"Manoj"),:);
assert(~isempty(L) && numel(unique(lower(string(L.Base))))==height(L), ...
    'NormalizationC:Log','Log must contain exactly one Manoj record per run.');
S=load(splitDatasetFile,'subject_id_train','subject_id_val','subject_id_test');
[sets,splitAudit]=SpikeScout_Resolve_Patient_Splits_C( ...
    {S.subject_id_train,S.subject_id_val,S.subject_id_test},additionalPatientSplits);
reviewed=patients(L.Base);
missing=setdiff(reviewed,string(vertcat(sets{:})));
assert(isempty(missing),'NormalizationC:Split', ...
    ['Reviewed patients absent from the reference: %s. ', ...
    'Set opts.additionalPatientSplits explicitly; zero-spike patients may have been omitted by old Step4.'], ...
    strjoin(missing,', '));
added=string(splitAudit.Subject(strcmp(splitAudit.AssignmentSource,'explicit_addition')));
assert(all(ismember(added,reviewed)),'NormalizationC:SplitInput', ...
    'An additional patient does not occur in the selected Step1 log.');
roles=["train","val","test"]; blocks=cell(height(L),1); channelLabels=strings(0,1);
for k=1:height(L)
    base=string(L.Base(k)); patient=patients(base);
    hit=cellfun(@(x) ismember(patient,x),sets);
    assert(sum(hit)==1,'NormalizationC:Split', ...
        'Run %s has no unique explicit patient assignment.',base);
    role=roles(hit);
    A=load(char(L.SpikeMat(k)),'metas'); B=load(char(L.NoSpikeMat(k)),'metas');
    assert(isfield(A,'metas') && isfield(B,'metas'),'NormalizationC:Metadata','Missing Step1 metas.');
    a=A.metas; b=B.metas;
    for name={'Fs','sample_ds','rawFile','chanLabels'}
        assert(isfield(a,name{1}) && isfield(b,name{1}), ...
            'NormalizationC:Metadata','Step1 metadata lacks %s.',name{1});
    end
    assert(double(a.Fs)==200 && double(b.Fs)==200, ...
        'NormalizationC:Clock','Expected Step1 sample_ds on the 200 Hz clock.');
    assert(strcmp(char(a.rawFile),char(b.rawFile)), ...
        'NormalizationC:Metadata','Positive/negative files name different raw recordings.');
    ca=string(a.chanLabels(:)); cb=string(b.chanLabels(:));
    assert(isequal(keys(ca),keys(cb)),'NormalizationC:Channels','Positive/negative channel orders differ.');
    if isempty(channelLabels), channelLabels=ca; end
    assert(isequal(keys(channelLabels),keys(ca)), ...
        'NormalizationC:Channels','Step1 run channel orders differ.');
    pos=double(a.sample_ds(:)); neg=double(b.sample_ds(:));
    verify_count(char(L.SpikeMat(k)),numel(pos),double(L.NSpikeSaved(k)));
    verify_count(char(L.NoSpikeMat(k)),numel(neg),double(L.NNoSpikeSaved(k)));
    sample=[pos;neg]; label=[ones(numel(pos),1);zeros(numel(neg),1)];
    source=[repmat("candidate_accepted",numel(pos),1);repmat("candidate_rejected",numel(neg),1)];
    if includeManual
        assert(isfield(a,'acceptedAnnotationTable') && istable(a.acceptedAnnotationTable) && ...
            ismember('onset_sec',a.acceptedAnnotationTable.Properties.VariableNames), ...
            'NormalizationC:Annotations','Step1 metadata must preserve acceptedAnnotationTable.onset_sec.');
        t=double(a.acceptedAnnotationTable.onset_sec(:));
        assert(all(isfinite(t)) && all(t>=0),'NormalizationC:Clock','Invalid reviewed onset seconds.');
        marked=unique(round(t*200)+1,'stable');
        tol=round(0.050*200);
        if isfield(a,'acceptMatchToleranceSec'), tol=round(double(a.acceptMatchToleranceSec)*200); end
        add=false(numel(marked),1);
        for j=1:numel(marked)
            add(j)=~any(abs(pos-marked(j))<=tol);
            assert(~any(abs(neg-marked(j))<=tol), ...
                'NormalizationC:Labels','A reviewed spike still matches a negative candidate in %s. Recreate Step1.',base);
        end
        manual=marked(add);
        sample=[sample;manual]; label=[label;ones(numel(manual),1)]; %#ok<AGROW>
        source=[source;repmat("manual_added",numel(manual),1)]; %#ok<AGROW>
    end
    assert(all(isfinite(sample)) && all(sample>=1) && all(sample==round(sample)), ...
        'NormalizationC:Clock','Invalid sample_ds in %s.',base);
    % Exact duplicate physical samples are retained once; conflicting labels fail.
    [~,first,group]=unique(sample,'stable');
    for j=1:numel(first)
        assert(numel(unique(label(group==j)))==1, ...
            'NormalizationC:Labels','The same event has both labels in %s.',base);
    end
    sample=sample(first); label=label(first); source=source(first); n=numel(sample);
    blocks{k}=table(repmat(base,n,1),repmat(patient,n,1), ...
        repmat(string(a.rawFile),n,1),(sample-1)/200,label,source, ...
        repmat(role,n,1),base+"|"+string(sample), ...
        'VariableNames',{'Base','Subject','RawFile','OnsetSec','Label','Source','Split','EventUID'});
end
E=vertcat(blocks{:});
assert(~isempty(E) && numel(unique(E.EventUID))==height(E), ...
    'NormalizationC:Events','Event plan must contain unique physical events.');
physical=E.RawFile+"|"+string(round(E.OnsetSec*200));
assert(numel(unique(physical))==height(E), ...
    'NormalizationC:Events','A physical event occurs under multiple run aliases.');
raws=unique(E.RawFile);
for k=1:numel(raws)
    assert(numel(unique(E.Split(E.RawFile==raws(k))))==1, ...
        'NormalizationC:Leakage','One raw recording was assigned to multiple splits.');
end
end

function out=patients(v)
out=unique(regexprep(lower(strtrim(string(v(:)))),'_run_?\d+.*$',''),'stable');
assert(all(strlength(out)>0),'NormalizationC:Patient','Empty patient identifiers.');
end
function out=keys(v)
out=regexprep(upper(strtrim(string(v(:)))),'\s+','');
end
function verify_count(file,n,expected)
w=whos('-file',file,'events');
assert(numel(w)==1 && w.size(1)==n && n==expected, ...
    'NormalizationC:LogMismatch','Step1 log, event array, and metadata counts disagree: %s',file);
end
