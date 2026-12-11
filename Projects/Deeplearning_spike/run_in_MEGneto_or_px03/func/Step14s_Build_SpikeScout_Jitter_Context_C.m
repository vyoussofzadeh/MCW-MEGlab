function R = Step14s_Build_SpikeScout_Jitter_Context_C(datasetFile,outFile,in)
% Build six real, normalized margin samples per epoch for training-only jitter.
% Source waveform arrays stay 151 samples. The trainer centers each new crop.
% in.preview=true reports raw coverage. in.maxRuns limits a pilot.
% in.localFIFs optionally maps exact paths with table columns SourceFIF,LocalFIF.
% Missing recordings, failed parity and QC windows remain unaugmented.
if nargin < 3 || isempty(in), in = struct(); end
options = struct('preview',false,'maxRuns',Inf,'localFIFs',table());
for field = fieldnames(in).'
    name = field{1};
    assert(isfield(options,name),'Unknown jitter context option %s.',name);
    options.(name) = in.(name);
end
assert(ischar(datasetFile) || (isstring(datasetFile) && isscalar(datasetFile)), ...
    'Supply one source epoch MAT path.');
datasetFile = char(datasetFile);
assert(isfile(datasetFile),'The source epoch MAT is unavailable.');
assert(H5F.is_hdf5(datasetFile)>0,'Use a v7.3 source dataset for partial waveform reads.');
[ok,entry] = fileattrib(char(datasetFile));
assert(ok && isscalar(entry),'Could not resolve the source dataset file.');
datasetFile = entry.Name;
validateattributes(options.preview,{'logical','numeric'},{'scalar','binary'});
validateattributes(options.maxRuns,{'numeric'},{'scalar','positive'});
assert(isinf(options.maxRuns) || options.maxRuns==fix(options.maxRuns), ...
    'maxRuns must be an integer or Inf.');

required = {'EventPlan','RunRecords','ClinicalEpochs','buildInfo','preprocessSpec', ...
    'normalizationC','chanLabels','FsModel','Cmodel','Tmodel'};
roles = {'train','val','test'};
fields = [required,strcat('event_uid_',roles),strcat('y_',roles)];
available = who('-file',datasetFile);
assert(all(ismember(fields,available)),'The dataset is missing baseline epoch provenance.');
extraFields = intersect({'ClinicalNoSpikeEpochs','ClinicalBackgroundEpochs'},available,'stable');
D = load(datasetFile,fields{:},extraFields{:});
assert(D.buildInfo.complete && isequal([D.FsModel D.Cmodel D.Tmodel],[200 306 151]) && ...
    isequal(D.buildInfo.windowSec,[-0.25 0.50]) && ...
    strcmp(D.normalizationC.version,'run_type_robust_v1') && ...
    isequal(D.preprocessSpec.bpFreq,[1 70]) && ...
    strcmp(D.preprocessSpec.lineNoiseMethod,'notch') && ...
    isequal(D.preprocessSpec.notchBandHz,[59 61]), ...
    'Use the completed 1-70 Hz, 200 Hz, 151-sample Normalization C dataset.');
events = aligned_events(D,roles,extraFields);
EventUID = events.EventUID;
[sourceFiles,~,group] = unique(events.RawFile,'stable');
localFiles = find_local_files(sourceFiles,options.localFIFs);
Recordings = table(sourceFiles,localFiles,accumarray(group,1),isfile(localFiles), ...
    'VariableNames',{'SourceFIF','LocalFIF','Windows','Available'});
Recordings.ReadyWindows = zeros(height(Recordings),1);
Recordings.Status = repmat("raw_unavailable",height(Recordings),1);
Recordings.Status(Recordings.Available) = "available";
Recordings.Error = strings(height(Recordings),1);
R = struct('DatasetFile',datasetFile,'OutFile','','Recordings',Recordings);
fprintf('%d of %d source FIFs are accessible (%d of %d pooled windows).\n', ...
    nnz(Recordings.Available),height(Recordings),sum(Recordings.Windows(Recordings.Available)),height(events));
if options.preview, return; end
assert(any(Recordings.Available),'No source FIFs are accessible. Check the preview or supply localFIFs.');
assert(exist('SpikeScout_Prepare_Run_C','file')==2 && ...
    exist('SpikeScout_NormalizationC','file')==2 && exist('ft_preprocessing','file')==2, ...
    'Add FieldTrip and the Normalization C preparation helpers to the MATLAB path.');
headerReader = which('ft_read_header');
assert(~isempty(headerReader),'Add FieldTrip and run ft_defaults before building jitter context.');
% Use the MNE readers packaged with this FieldTrip version so older MNE
% copies cannot shadow the FIF routines used by ft_read_header.
mneDir = fullfile(fileparts(fileparts(headerReader)),'external','mne');
if isfile(fullfile(mneDir,'fiff_read_epochs.m'))
    addpath(mneDir,'-begin');
end
assert(nargin>=2 && strlength(string(outFile))>0,'Supply an output context MAT path.');
[folder,stem,ext] = fileparts(char(outFile));
assert(strcmpi(ext,'.mat'),'The context output must be a .mat file.');
if isempty(folder), folder = pwd; end
if ~isfolder(folder), mkdir(folder); end
[ok,entry] = fileattrib(folder);
assert(ok && isscalar(entry),'Could not resolve the output folder.');
folder = entry.Name;
outFile = fullfile(folder,[stem ext]);
assert(~isfile(outFile) && ~isfolder(outFile),'Choose a fresh context output file.');

fs = 200;
margin = 3;
context = struct('Version','spikescout_jitter_margin_v1','Fs',fs,'MarginSamples',margin, ...
    'WindowSec',D.buildInfo.windowSec,'DatasetFile',datasetFile,'DatasetStamp',file_stamp(datasetFile));
helpers = {which('SpikeScout_Prepare_Run_C'),which('SpikeScout_NormalizationC'), ...
    which('ft_preprocessing'),which('ft_resampledata')};
assert(all(~cellfun(@isempty,helpers)),'The original FieldTrip resampling helper is unavailable.');
fifReaders = {headerReader,which('fiff_setup_read_raw'),which('fiff_read_epochs')};
helpers = [helpers,fifReaders(~cellfun(@isempty,fifReaders))];
helperStamps = cellfun(@file_stamp,helpers,'UniformOutput',false);
baseline = matfile(datasetFile);
Margins = zeros(height(events),306,2*margin,'single');
Ready = false(height(events),1);
events.Status = Recordings.Status(group);
events.RelativeRMS = nan(height(events),1);

parts = [outFile '.parts'];
if ~isfolder(parts), mkdir(parts); end
lock = fullfile(parts,'.building');
lockFile = java.io.File(lock);
assert(lockFile.mkdir(),'Another jitter context build is using %s.',parts);
unlock = onCleanup(@() rmdir(lock)); %#ok<NASGU>
assert(~isfile(outFile),'The context output already exists.');
runs = find(Recordings.Available);
runs = runs(1:min(numel(runs),options.maxRuns));
runRecords = string(cellfun(@(r)r.rawFile,D.RunRecords,'UniformOutput',false));
assert(numel(unique(runRecords))==numel(runRecords),'Duplicate original recording metadata.');
for k = 1:numel(runs)
    r = runs(k);
    rows = find(group==r);
    planned = events(rows,{'Split','SourceRow','EventUID','OnsetSec','Label'});
    prep = run_options(D,events.IsManoj(rows),sourceFiles(r),runRecords);
    markRows = group==r & events.Label==1;
    % Include recorded positive events outside the enrolled dataset if available.
    known = double(D.EventPlan.OnsetSec(string(D.EventPlan.RawFile)==sourceFiles(r) & D.EventPlan.Label==1));
    known = unique([events.OnsetSec(markRows); known(isfinite(known) & known>=0)]);
    rawFile = char(localFiles(r));
    recipe = struct('Context',context,'RawFIF',rawFile,'RawStamp',file_stamp(rawFile), ...
        'Preparation',prep,'Helpers',{helpers},'HelperStamps',{helperStamps}, ...
        'BuilderStamp',file_stamp([mfilename('fullpath') '.m']),'Events',planned,'Marks',known);
    partFile = fullfile(parts,sprintf('run_%04d.mat',r));
    fprintf('Jitter context run %d/%d | %d windows.\n',k,numel(runs),numel(rows));
    try
        part = read_part(partFile,recipe,baseline,fs,margin);
    catch ME
        if strcmp(ME.identifier,'MATLAB:OperationTerminatedByUser'), rethrow(ME); end
        if contains(ME.message,'fiff_read_epochs') && isempty(which('fiff_read_epochs'))
            error('SpikeScout:JitterFIFReader', ...
                ['FieldTrip could not read %s because fiff_read_epochs is missing. ' ...
                'Check the bundled MNE readers in %s. MATLAB reported: %s'], ...
                rawFile,mneDir,ME.message);
        end
        Recordings.Status(r) = "build_failed";
        Recordings.Error(r) = string(ME.message);
        events.Status(rows) = "build_failed";
        warning('SpikeScout:JitterRun','Could not prepare %s. %s',rawFile,ME.message);
        continue;
    end
    Margins(rows,:,:) = part.Margins;
    Ready(rows) = part.Ready;
    events.Status(rows) = part.Status;
    events.RelativeRMS(rows) = part.RelativeRMS;
    Recordings.ReadyWindows(r) = nnz(part.Ready);
    Recordings.Status(r) = "checked";
    fprintf('Verified context for %d/%d windows.\n',nnz(part.Ready),numel(rows));
end
assert(any(Ready),'No expanded windows passed parity and QC. Inspect the raw-file paths and preprocessing helper.');
assert(isequal(file_stamp(datasetFile), context.DatasetStamp),'The dataset changed during context preparation.');
fprintf('Hashing the source dataset so the context can be used on another host.\n');
context.DatasetSHA256 = SpikeScout_Jitter_File_SHA256_C(datasetFile);
assert(isequal(file_stamp(datasetFile),context.DatasetStamp),'The dataset changed while it was hashed.');
Audit = events;
stage = [tempname(folder) '.mat'];
cleanup = onCleanup(@() delete_stage(stage)); %#ok<NASGU>
save(stage,'context','EventUID','Margins','Ready','Audit','Recordings','-v7.3');
atomic_move(stage,outFile);
R.OutFile = outFile;
R.Recordings = Recordings;
R.Audit = Audit;
R.Coverage = table(height(events),nnz(Ready),nnz(Ready & events.Label==1), ...
    nnz(Ready & events.Label==0),'VariableNames', ...
    {'TotalWindows','ReadyWindows','ReadyMarked','ReadyNegative'});
disp(R.Coverage)
fprintf('Saved jitter context: %s\n',outFile);
end

function T = aligned_events(D,roles,extraFields)
E = D.EventPlan(logical(D.EventPlan.Keep),:);
T = event_rows(E.Split,E.SplitRow,E.EventUID,E.Label,E.RawFile,E.OnsetSec,true(height(E),1));
C = D.ClinicalEpochs(logical(D.ClinicalEpochs.Keep),:);
T = [T; event_rows(repmat("train",height(C),1),C.output_array_row,C.event_uid, ...
    ones(height(C),1),C.raw_file,C.onset_local_seconds,false(height(C),1))];
for k = 1:numel(extraFields)
    N = D.(extraFields{k});
    N = N(logical(N.Keep),:);
    T = [T; event_rows(repmat("train",height(N),1),N.output_array_row,N.EventUID, ...
        N.Label,N.RawFile,N.OnsetSec,false(height(N),1))];
end
blocks = cell(numel(roles),1);
for k = 1:numel(roles)
    role = roles{k};
    B = sortrows(T(T.Split==role,:),'SourceRow');
    ids = string(D.(['event_uid_' role])(:));
    assert(isequal(B.SourceRow,(1:numel(ids))') && isequal(B.EventUID,ids) && ...
        isequal(B.Label,double(D.(['y_' role])(:))), ...
        'Saved %s waveform rows differ from their source event metadata.',role);
    blocks{k} = B;
end
T = vertcat(blocks{:});
assert(numel(unique(T.EventUID))==height(T) && ...
    all(~ismissing(T.RawFile) & strlength(T.RawFile)>0) && ...
    all(isfinite(T.OnsetSec) & T.OnsetSec>=0), 'Invalid or duplicate recorded event provenance.');
end

function E = event_rows(split,row,uid,label,raw,onset,isManoj)
E = table(string(split),double(row),string(uid),double(label),string(raw),double(onset),isManoj, ...
    'VariableNames',{'Split','SourceRow','EventUID','Label','RawFile','OnsetSec','IsManoj'});
end

function local = find_local_files(source,mappings)
local = source;
if isempty(mappings), return; end
assert(istable(mappings) && all(ismember({'SourceFIF','LocalFIF'},mappings.Properties.VariableNames)), ...
    'localFIFs must be a table with SourceFIF and LocalFIF columns.');
keys = string(mappings.SourceFIF);
assert(numel(unique(keys))==numel(keys) && all(ismember(keys,source)), ...
    'Every SourceFIF mapping must name one unique recorded source path.');
[found,row] = ismember(source,keys);
local(found) = string(mappings.LocalFIF(row(found)));
end

function prep = run_options(D,isManoj,source,runRecords)
assert(all(isManoj) || ~any(isManoj),'A recording has mixed preparation provenance.');
if all(isManoj)
    match = find(runRecords==source);
    assert(isscalar(match),'Missing original Manoj run preprocessing metadata.');
    prep = D.RunRecords{match}.options;
else
    prep = D.preprocessSpec;
    prep.badChannels = strings(0,1);
    prep.excludedIntervalsSec = zeros(0,2);
end
prep.channelLabels = D.chanLabels;
end

function part = read_part(checkpoint,recipe,baseline,fs,margin)
if isfile(checkpoint)
    previous = load(checkpoint,'recipe','part');
    if isequaln(previous.recipe,recipe)
        part = previous.part;
        fprintf('Reusing checked context from %s.\n',checkpoint);
        return;
    end
end
prepared = SpikeScout_Prepare_Run_C(recipe.RawFIF,recipe.Preparation);
assert(prepared.Fs==fs && size(prepared.data,1)==306 && isinf(prepared.normalization.clipLimit), ...
    'Jitter margins require the original 200 Hz, 306-channel unclipped Normalization C input.');
channelKeys = @(x) regexprep(upper(strtrim(string(x))),'\s+','');
assert(isequal(channelKeys(prepared.channelLabels(:)), ...
    channelKeys(recipe.Preparation.channelLabels(:))), 'Rebuilt channel order differs from the dataset.');
n = height(recipe.Events);
part = struct('Margins',zeros(n,306,2*margin,'single'),'Ready',false(n,1), ...
    'Status',repmat("not_checked",n,1),'RelativeRMS',nan(n,1));
scales = repmat(prepared.normalization.scaleMag,306,1);
scales(strcmp(prepared.normalization.channelTypes,'grad')) = prepared.normalization.scaleGrad;
masked = prepared.normalization.badChannelMask(:);
for split = ["train","val","test"]
    take = find(recipe.Events.Split==split);
    [sourceRows,order] = sort(recipe.Events.SourceRow(take));
    take = take(order);
    name = ['X_' char(split)];
    for j = 1:64:numel(take)
        group = j:min(j+63,numel(take));
        % Source rows from one recording usually occupy nearby blocks.
        % Limit the contiguous read even when the source layout is sparse.
        blocks = floor((sourceRows(group)-1)/128);
        for block = unique(blocks(:)).'
            use = group(blocks==block);
            first = sourceRows(use(1));
            saved = baseline.(name)(first:sourceRows(use(end)),1:306,1:151);
            for index = use(:).'
                row = take(index);
                spikeTime = recipe.Events.OnsetSec(row);
                center = round(spikeTime*fs)+1;
                ix = center+(-50-margin:100+margin);
                if ix(1)<1 || ix(end)>size(prepared.data,2) || ~all(prepared.goodSamples(ix))
                    part.Status(row) = "margin_outside_or_qc";
                    continue;
                end
                if recipe.Events.Label(row)==0 && any(recipe.Marks*fs>=ix(1)-1 & recipe.Marks*fs<=ix(end)-1)
                    part.Status(row) = "known_spike_in_jitter_support";
                    continue;
                end
                central = reshape(saved(sourceRows(index)-first+1,:,:),306,151);
                [outside,relative,ok] = make_margins(prepared.data(:,ix),central,scales,masked,margin);
                part.RelativeRMS(row) = relative;
                part.Status(row) = "center_parity_failed";
                if ok
                    part.Margins(row,:,:) = reshape(outside,[1,306,2*margin]);
                    part.Ready(row) = true;
                    part.Status(row) = "ready";
                end
            end
        end
    end
end
assert(isequal(file_stamp(recipe.RawFIF),recipe.RawStamp),'Recording changed during context preparation.');
stage = [tempname(fileparts(checkpoint)) '.mat'];
cleanup = onCleanup(@() delete_stage(stage)); %#ok<NASGU>
save(stage,'recipe','part','-v7.3');
[ok,message] = movefile(stage,checkpoint,'f');
assert(ok,'Could not save the run checkpoint: %s',message);
end

function [outside,relative,ok] = make_margins(expanded,saved,scales,masked,margin)
if ~all(all(isfinite(expanded(~masked,:))))
    outside = [];
    relative = NaN;
    ok = false;
    return;
end
middle = margin+(1:size(saved,2));
center = median(expanded(:,middle),2);
normalized = (expanded-center)./scales;
normalized(masked,:) = 0;
delta = double(single(normalized(:,middle)))-double(saved);
relative = norm(delta(:))/max(norm(double(saved(:))),eps);
ok = relative<=1e-4 && all(all(abs(delta)<=1.1e-3+1e-4*abs(double(saved))));
outside = single(normalized(:,[1:margin,middle(end)+(1:margin)]));
end

function stamp = file_stamp(file)
info = dir(file);
assert(isscalar(info) && ~info.isdir,'Missing or ambiguous file %s.',file);
stamp = [info.bytes info.datenum];
end

function atomic_move(source,destination)
a = java.io.File(source);
b = java.io.File(destination);
javaMethod('move','java.nio.file.Files',a.toPath(),b.toPath(),javaArray('java.nio.file.CopyOption',0));
end

function delete_stage(path)
if isfile(path), delete(path); end
end
