function group = Step14j_Group_Transient_Events(datasetFile, ledger, Fs, windowSec)
% Group pooled windows that share samples in the same recording.
% Optional ClinicalNoSpikeEpochs supplies kept, explicitly negative windows
% using EventUID, RawFile, OnsetSec, Subject and Keep (Label, if saved, is 0).
assert(isfile(datasetFile), 'Step14j:Dataset', 'Dataset not found: %s', datasetFile);
validateattributes(Fs, {'numeric'}, {'scalar','real','finite','positive'});
validateattributes(windowSec, {'numeric'}, {'vector','numel',2,'real','finite'});
assert(windowSec(1) <= windowSec(2), 'Step14j:Window', 'Epoch bounds must be increasing.');
require_columns(ledger, {'EventUID','Subject','Label'}, 'ledger');
assert(height(ledger) > 0, 'Step14j:Ledger', 'The pooled event ledger is empty.');
assert(isstring(ledger.EventUID) && iscolumn(ledger.EventUID) && ...
    isstring(ledger.Subject) && iscolumn(ledger.Subject), 'Step14j:Ledger', ...
    'Ledger EventUID and Subject must be string columns.');
validateattributes(ledger.Label, {'numeric','logical'}, {'column','real'});

D = load(datasetFile, 'EventPlan','ClinicalEpochs');
assert(all(isfield(D, {'EventPlan','ClinicalEpochs'})), 'Step14j:Provenance', ...
    'The combined dataset must contain EventPlan and ClinicalEpochs.');
M = kept_rows(D.EventPlan, ...
    {'EventUID','RawFile','OnsetSec','Subject','Label'}, 'EventPlan');
C = kept_rows(D.ClinicalEpochs, ...
    {'event_uid','raw_file','onset_local_seconds','subject_key'}, 'ClinicalEpochs');

sourceUID = [string(M.EventUID(:)); string(C.event_uid(:))];
sourceSubject = subject_key([string(M.Subject(:)); string(C.subject_key(:))]);
sourceLabel = [double(M.Label(:)); ones(height(C),1)];
sourcePath = [string(M.RawFile(:)); string(C.raw_file(:))];
onset = [double(M.OnsetSec(:)); double(C.onset_local_seconds(:))];
if ismember('ClinicalNoSpikeEpochs',who('-file',datasetFile))
    extra = load(datasetFile,'ClinicalNoSpikeEpochs');
    N = kept_rows(extra.ClinicalNoSpikeEpochs, ...
        {'EventUID','RawFile','OnsetSec','Subject'}, 'ClinicalNoSpikeEpochs');
    if ismember('Label',N.Properties.VariableNames)
        validateattributes(N.Label,{'numeric','logical'},{'column','real'});
        assert(all(N.Label==0),'Step14j:ClinicalNoSpikeLabel', ...
            'Kept ClinicalNoSpikeEpochs must contain only Label=0 rows.');
    end
    sourceUID = [sourceUID; string(N.EventUID(:))];
    sourceSubject = [sourceSubject; subject_key(string(N.Subject(:)))];
    sourceLabel = [sourceLabel; zeros(height(N),1)];
    sourcePath = [sourcePath; string(N.RawFile(:))];
    onset = [onset; double(N.OnsetSec(:))];
end
assert(valid_unique_ids(sourceUID) && valid_unique_ids(ledger.EventUID), ...
    'Step14j:EventUID', 'Source and ledger event UIDs must be nonempty and unique.');
[found, sourceRow] = ismember(ledger.EventUID, sourceUID);
assert(numel(sourceUID) == height(ledger) && all(found), 'Step14j:EventJoin', ...
    ['The %d pooled rows and %d kept provenance rows must match by exact EventUID. ' ...
     '%d pooled rows have no kept provenance.'], height(ledger), numel(sourceUID), nnz(~found));

subject = ledger.Subject;
assert(all(~ismissing(subject) & strlength(subject) > 0) && ...
    isequal(subject, sourceSubject(sourceRow)), 'Step14j:Subject', ...
    'Canonical subject IDs disagree between the ledger and source provenance.');
assert(all(ismember(ledger.Label,[0 1])) && isequal(double(ledger.Label),sourceLabel(sourceRow)), ...
    'Step14j:Label', 'Binary labels disagree between the ledger and source provenance.');

rawPath = replace(strtrim(sourcePath(sourceRow)), '\', '/');
assert(all(~ismissing(rawPath) & strlength(rawPath) > 0), 'Step14j:Recording', ...
    'A pooled event has no source recording path.');
windowsPath = ~cellfun(@isempty, regexp(cellstr(rawPath), '^(?:[A-Za-z]:/|//)', 'once'));
rawPath(windowsPath) = lower(rawPath(windowsPath));
assert(all(~endsWith(rawPath, '/')), 'Step14j:Recording', 'A source recording path has no filename.');
recordings = unique(table(subject, rawPath));
assert(numel(unique(recordings.rawPath)) == height(recordings), 'Step14j:Recording', ...
    'One recording path is associated with multiple canonical subject IDs.');
recording = findgroups(subject, rawPath);

onset = onset(sourceRow);
assert(all(isfinite(onset) & onset >= 0), 'Step14j:Onset', ...
    'A source event has invalid recording-relative onset seconds.');
center = round(onset * double(Fs)) + 1;
firstSample = center + round(double(windowSec(1)) * double(Fs));
lastSample = center + round(double(windowSec(2)) * double(Fs));
assert(all(isfinite(lastSample) & firstSample >= 1), 'Step14j:Onset', ...
    'A kept window falls before the recording or has an invalid sample index.');
group = overlap_components(recording, firstSample, lastSample);
end

function require_columns(T, columns, label)
assert(istable(T) && all(ismember(columns,T.Properties.VariableNames)), ...
    'Step14j:Provenance', '%s is missing required event provenance columns.', label);
end

function T = kept_rows(T, columns, label)
require_columns(T, [{'Keep'}, columns], label);
validateattributes(T.Keep, {'numeric','logical'}, {'column','real'});
assert(all(ismember(T.Keep,[0 1])), 'Step14j:Provenance', ...
    '%s Keep must contain binary flags.', label);
T = T(logical(T.Keep),:);
end

function tf = valid_unique_ids(uid)
tf = all(~ismissing(uid) & strlength(strtrim(uid)) > 0) && ...
    numel(unique(uid)) == numel(uid);
end

function key = subject_key(value)
key = regexprep(lower(strtrim(value)), '_run_?\d+.*$', '');
key = regexprep(key, '[^a-z0-9]', '');
end

function group = overlap_components(recording, firstSample, lastSample)
% Sweep in sample order within each recording. The running right edge
% makes chains of directly overlapping windows a single component.
n = numel(recording);
[ordered, rowOrder] = sortrows([recording, firstSample, lastSample], [1 2 3]);
group = zeros(n,1);
lastRecording = 0;
rightEdge = -Inf;
component = 0;
for k = 1:n
    if ordered(k,1) ~= lastRecording || ordered(k,2) > rightEdge
        component = component + 1;
        lastRecording = ordered(k,1);
        rightEdge = ordered(k,3);
    else
        rightEdge = max(rightEdge, ordered(k,3));
    end
    group(rowOrder(k)) = component;
end
end
