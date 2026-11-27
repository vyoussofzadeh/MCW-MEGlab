function [sets, audit] = SpikeScout_Resolve_Patient_Splits_C(referenceSets, additional)
% Preserve all reference assignments; add ONLY explicitly assigned new patients.
% referenceSets: {trainIDs,valIDs,testIDs}; additional: N-by-2 cellstr
% {patient,'train'|'val'|'test'}. Run aliases are canonicalized before checks.
% No automatic assignment, random split, or removal of missing patients.
if nargin<2 || isempty(additional), additional=cell(0,2); end
assert(iscell(referenceSets) && numel(referenceSets)==3, ...
    'NormalizationC:SplitInput','Expected reference train, val and test lists.');
sets=cell(1,3); roles={'train','val','test'};
for k=1:3
    sets{k}=unique(canonical(referenceSets{k}),'stable');
end
for a=1:3
    for b=a+1:3
        overlap=intersect(sets{a},sets{b});
        assert(isempty(overlap),'NormalizationC:Leakage', ...
            'Reference patients occur in multiple splits: %s',strjoin(overlap,', '));
    end
end
subjects=vertcat(sets{:}); assigned=cell(0,1);
for k=1:3, assigned=[assigned;repmat(roles(k),numel(sets{k}),1)]; end %#ok<AGROW>
origin=repmat({'reference'},numel(subjects),1);
assert(iscell(additional) && size(additional,2)==2, ...
    'NormalizationC:SplitInput','additionalPatientSplits must be an N-by-2 cell array.');
newIDs=canonical(additional(:,1)); newRoles=text_cells(additional(:,2));
newRoles=cellfun(@(x) lower(strtrim(x)),newRoles,'UniformOutput',false);
assert(numel(unique(newIDs))==numel(newIDs), ...
    'NormalizationC:DuplicateAssignment','A new patient has duplicate assignments or run aliases.');
assert(all(ismember(newRoles,roles)), ...
    'NormalizationC:InvalidSplit','Use only train, val or test as explicit split names.');
existing=intersect(newIDs,subjects);
assert(isempty(existing),'NormalizationC:ExistingAssignment', ...
    'Cannot change a reference assignment through additionalPatientSplits: %s',strjoin(existing,', '));
for k=1:numel(newIDs)
    role=find(strcmp(roles,newRoles{k}));
    sets{role}{end+1,1}=newIDs{k};
end
audit=struct('Subject',{[subjects;newIDs]}, ...
    'Split',{[assigned;newRoles]}, ...
    'AssignmentSource',{[origin;repmat({'explicit_addition'},numel(newIDs),1)]});
end

function ids=canonical(v)
ids=text_cells(v);
ids=cellfun(@(x) regexprep(lower(strtrim(x)),'_run_?\d+.*$',''), ...
    ids,'UniformOutput',false);
assert(all(~cellfun(@isempty,ids)),'NormalizationC:Patient','Patient identifiers must be nonempty.');
end
function out=text_cells(v)
if iscell(v), out=v(:); else, out=cellstr(v); out=out(:); end
for k=1:numel(out)
    assert(ischar(out{k}) || (isstring(out{k}) && isscalar(out{k})), ...
        'NormalizationC:SplitInput','Patient and split identifiers must be text.');
    out{k}=char(out{k});
end
end
