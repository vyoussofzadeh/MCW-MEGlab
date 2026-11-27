function Step14i_Write_Pooled_Transient_Fold(datasetFile, outFile, ledger, trainMask, valMask, testMask, splitMode)
% Write a fold from a pooled train/val/test row ledger.
% SourceSplit is 1=train, 2=val, or 3=test. SourceRow is 1-based.
% Each output split follows ledger order. Empty val/test splits are omitted.
% The default 'patient' mode isolates subjects. In 'event' mode,
% ledger.EventGroup is a positive integer ID shared by rows of one event.

narginchk(6,7);
if nargin < 7, splitMode = 'patient'; end
assert((ischar(splitMode) && isrow(splitMode)) || ...
    (isstring(splitMode) && isscalar(splitMode) && ~ismissing(splitMode)), ...
    'Step14i:SplitMode', 'Split mode must be patient or event.');
splitMode = char(splitMode);
assert(any(strcmp(splitMode,{'patient','event'})), ...
    'Step14i:SplitMode', 'Split mode must be patient or event.');
eventMode = strcmp(splitMode,'event');
assert((ischar(datasetFile) && isrow(datasetFile)) || ...
    (isstring(datasetFile) && isscalar(datasetFile) && ~ismissing(datasetFile)), ...
    'Specify a source MAT file path.');
assert((ischar(outFile) && isrow(outFile)) || ...
    (isstring(outFile) && isscalar(outFile) && ~ismissing(outFile)), ...
    'Specify an output MAT file path.');
datasetFile = char(datasetFile);
assert(isfile(datasetFile), 'Source dataset is missing: %s', datasetFile);
[outDir,stem,ext] = fileparts(char(outFile));
if isempty(outDir), outDir = pwd; end
assert(strcmpi(ext,'.mat') && isfolder(outDir), ...
    'The output must be a .mat file in an existing directory.');
[ok,dirInfo] = fileattrib(outDir);
assert(ok && isscalar(dirInfo), 'Could not resolve the output directory: %s', outDir);
outDir = dirInfo.Name;
outFile = fullfile(outDir,[stem ext]);
assert(~isfile(outFile) && ~isfolder(outFile), 'Output already exists: %s', outFile);
assert(usejava('jvm'), 'A MATLAB session with Java is required to publish the fold.');

required = {'SourceSplit','SourceRow','Subject','Label','EventUID'};
assert(istable(ledger) && all(ismember(required,ledger.Properties.VariableNames)) && ...
    height(ledger)>0, ...
    'The ledger must contain SourceSplit, SourceRow, Subject, Label, and EventUID.');
n = height(ledger);
validateattributes(ledger.SourceSplit,{'numeric'},{'column','numel',n,'real','integer','>=',1,'<=',3});
validateattributes(ledger.SourceRow,{'numeric'},{'column','numel',n,'real','integer','positive','finite'});
validateattributes(ledger.Label,{'numeric','logical'},{'column','numel',n,'real'});
assert(all(ismember(ledger.Label,[0 1])), 'Ledger labels must be binary.');
assert(isstring(ledger.Subject) && iscolumn(ledger.Subject) && ...
    isstring(ledger.EventUID) && iscolumn(ledger.EventUID), ...
    'Ledger subjects and event UIDs must be string columns.');
patient = regexprep(lower(strtrim(ledger.Subject)),'_run_?\d+.*$','');
patient = regexprep(patient,'[^a-z0-9]','');
assert(all(~ismissing(patient) & strlength(patient)>0), 'Missing subject ID.');
assert(all(~ismissing(ledger.EventUID) & strlength(strtrim(ledger.EventUID))>0) && ...
    numel(unique(ledger.EventUID))==n, 'Ledger event UIDs must be present and unique.');
sourceSplit = double(ledger.SourceSplit);
sourceRow = double(ledger.SourceRow);
assert(size(unique([sourceSplit sourceRow],'rows'),1)==n, ...
    'The ledger references the same source row more than once.');

masks = [validate_mask(trainMask,n), validate_mask(valMask,n), validate_mask(testMask,n)];
assert(any(masks(:,1)), 'The training split must contain at least one row.');
assert(all(sum(masks,2)<=1), 'Fold masks assign a row to multiple splits.');
roles = {'train','val','test'};
groups = patient;
if eventMode
    assert(ismember('EventGroup',ledger.Properties.VariableNames), ...
        'Step14i:MissingEventGroup', 'Event mode requires ledger.EventGroup.');
    validateattributes(ledger.EventGroup,{'numeric'}, ...
        {'column','numel',n,'real','finite','integer','positive'}, ...
        mfilename,'ledger.EventGroup');
    groups = ledger.EventGroup;
end
for a = 1:2
    for b = a+1:3
        shared = intersect(groups(masks(:,a)),groups(masks(:,b)));
        if eventMode && ~isempty(shared)
            error('Step14i:EventGroupOverlap', 'EventGroup %s appears in both %s and %s output splits.', ...
                char(string(shared(1))),roles{a},roles{b});
        end
        assert(isempty(shared), 'A subject appears in multiple output splits.');
    end
end

% Older MAT files can load an entire array even when indexed through matfile.
assert(H5F.is_hdf5(datasetFile)>0, 'Source dataset must be a v7.3 MAT file.');
xNames = strcat('X_',roles);
src = matfile(datasetFile);
vars = whos(src);
waveformSize = [];
waveformClass = '';
for k = 1:3
    entry = vars(strcmp({vars.name},xNames{k}));
    assert(isscalar(entry), 'Source dataset is missing %s.', xNames{k});
    assert(numel(entry.size)==3 && all(entry.size(2:3)>0) && ...
        any(strcmp(entry.class,{'single','double'})) && ~entry.sparse && ~entry.complex, ...
        'Expected a real floating-point N-by-C-by-T array in %s.', xNames{k});
    if isempty(waveformSize)
        waveformSize = entry.size(2:3);
        waveformClass = entry.class;
    end
    assert(isequal(entry.size(2:3),waveformSize) && strcmp(entry.class,waveformClass), ...
        'Source waveform arrays must share channel count, sample count, and type.');
    assert(all(sourceRow(sourceSplit==k)<=entry.size(1)), ...
        'A ledger row is out of bounds for %s.', xNames{k});
end

activeRoles = find(any(masks,1));
common = intersect({'Fs','tsec','Tsummary'},{vars.name},'stable');
meta = struct();
if ~isempty(common)
    meta = load(datasetFile,common{:});
end
for k = activeRoles
    keep = masks(:,k);
    meta.(['y_' roles{k}]) = double(ledger.Label(keep));
    meta.(['subject_id_' roles{k}]) = cellstr(ledger.Subject(keep));
    meta.(['event_uid_' roles{k}]) = ledger.EventUID(keep);
end

% Stage beside the output and publish only after all arrays have been written.
stage = [tempname(outDir) '.mat'];
removeStage = onCleanup(@() delete_stage(stage)); %#ok<NASGU>
save(stage,'-struct','meta','-v7.3');
dst = matfile(stage,'Writable',true);
C = waveformSize(1);
T = waveformSize(2);
bytesPerValue = 4 + 4*strcmp(waveformClass,'double');
rowsPerChunk = max(1,min(128,floor(16*1024^2/(C*T*bytesPerValue))));

for k = activeRoles
    destName = xNames{k};
    foldRows = find(masks(:,k));
    dst.(destName)(numel(foldRows),C,T) = cast(0,waveformClass);
    for start = 1:rowsPerChunk:numel(foldRows)
        destRows = start:min(start+rowsPerChunk-1,numel(foldRows));
        ledgerRows = foldRows(destRows);
        X = zeros(numel(destRows),C,T,waveformClass);
        for s = 1:3
            positions = find(sourceSplit(ledgerRows)==s);
            [orderedRows,order] = sort(sourceRow(ledgerRows(positions)));
            positions = positions(order);

            % Read bounded contiguous spans. Map the rows back to ledger order.
            first = 1;
            while first<=numel(orderedRows)
                last = first;
                while last<numel(orderedRows) && orderedRows(last+1)-orderedRows(last)<=4 && ...
                        orderedRows(last+1)-orderedRows(first)<rowsPerChunk
                    last = last+1;
                end
                beginRow = orderedRows(first);
                block = src.(xNames{s})(beginRow:orderedRows(last),1:C,1:T);
                X(positions(first:last),:,:) = block(orderedRows(first:last)-beginRow+1,:,:);
                first = last+1;
            end
        end
        dst.(destName)(destRows,1:C,1:T) = X;
    end
end
clear dst

% Java's move without REPLACE_EXISTING refuses a file created during staging.
try
    stageFile = java.io.File(stage);
    finalFile = java.io.File(char(outFile));
    javaMethod('move','java.nio.file.Files',stageFile.toPath(),finalFile.toPath(), ...
        javaArray('java.nio.file.CopyOption',0));
catch ME
    error('Could not finalize fold dataset %s: %s',outFile,ME.message);
end
end

function mask = validate_mask(value,n)
if isempty(value)
    mask = false(n,1);
    return
end
assert((islogical(value) || isnumeric(value)) && isreal(value) && ...
    isvector(value) && numel(value)==n && all(ismember(value(:),[0 1])), ...
    'Each supplied fold mask must be a binary vector with one entry per ledger row.');
mask = logical(value(:));
end

function delete_stage(path)
if isfile(path), delete(path); end
end