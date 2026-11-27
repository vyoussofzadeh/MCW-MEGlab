function outModelFile = Step12k_Pack_ManojHardNegative_SpikeScoutBundle(optsIn)
% Package the selected Manoj hard-negative network for the SpikeScout app.
% Run on MEGneto, where the checkpoint, dataset, and source event metadata
% are available. No training, raw-data processing, or epoch-array loading
% is performed. Existing models are preserved.
%
% Usage:
%   bundleFile = Step12k_Pack_ManojHardNegative_SpikeScoutBundle;
%   bundleFile = Step12k_Pack_ManojHardNegative_SpikeScoutBundle(opts);

if nargin<1 || isempty(optsIn)
    optsIn = struct();
end
if ispc
    megRoot = 'Z:\';
else
    megRoot = '/MEG_data';
end
opts.modelFile = fullfile(megRoot,'MEG_Tools','SpikeScout','model', ...
    'Step12e_model_reviewer_hardnegative_ManojOnly_fromscratch.mat');
dataRoot = fullfile(megRoot,'AHW_SpikeAnalysis','Processed', ...
    'Spike-NoSpike_Mat_files_candidateRejected');
opts.datasetFile = fullfile(dataRoot, ...
    'dataset_DL_ready_candidateRejected_ManojOnly_win_m250_p500_bp5_50.mat');
opts.eventRoot = fullfile(dataRoot,'Manoj');
opts.outModelFile = '';
fields = fieldnames(optsIn);
for ii = 1:numel(fields)
    opts.(fields{ii}) = optsIn.(fields{ii});
end

assert(isfile(opts.modelFile),'Checkpoint not found:\n%s',opts.modelFile);
assert(isfile(opts.datasetFile),'Matching Manoj dataset not found:\n%s',opts.datasetFile);
assert(isfolder(opts.eventRoot),'Source event metadata folder not found:\n%s',opts.eventRoot);

fprintf('Reading selected Manoj checkpoint:\n%s\n',opts.modelFile);
M = load(opts.modelFile,'bestNet','bestEpoch','opts');
assert(isfield(M,'bestNet') && isa(M.bestNet,'dlnetwork'), ...
    'Checkpoint must contain bestNet as a dlnetwork.');
assert(isfield(M,'bestEpoch') && isscalar(M.bestEpoch) && ...
    isfinite(M.bestEpoch) && M.bestEpoch>=1, ...
    'A trained bestEpoch >= 1 is required; epoch zero is initialization.');

if isfield(M,'opts') && isfield(M.opts,'reviewerDatasetFile')
    [~,expectedBase,expectedExt] = fileparts(char(M.opts.reviewerDatasetFile));
    [~,providedBase,providedExt] = fileparts(char(opts.datasetFile));
    assert(strcmp([expectedBase expectedExt],[providedBase providedExt]), ...
        ['Checkpoint and dataset filenames do not match. Use the dataset ', ...
        'used to train this checkpoint.']);
end

fprintf('Reading matching training normalization (not epoch arrays)...\n');
D = load(opts.datasetFile,'mu','sig','Fs', ...
    'base_train','base_val','base_test','y_val','y_test');
required = {'mu','sig','Fs','base_train','base_val','base_test'};
for ii = 1:numel(required)
    assert(isfield(D,required{ii}),'Dataset is missing %s.',required{ii});
end
allInfo = whos('-file',opts.datasetFile);
info = allInfo(strcmp({allInfo.name},'X_train'));
assert(numel(info)==1 && numel(info.size)==3, ...
    'Expected top-level X_train with dimensions epochs x channels x time.');
Cmodel = double(info.size(2));
Tmodel = double(info.size(3));
FsModel = double(D.Fs);
mu = single(D.mu(:));
sig = single(D.sig(:));
assert(isscalar(FsModel) && isfinite(FsModel) && FsModel>0, ...
    'Invalid dataset sampling rate.');
assert(numel(mu)==Cmodel && numel(sig)==Cmodel && ...
    all(isfinite(mu)) && all(isfinite(sig)) && all(sig>0), ...
    'Dataset normalization is invalid or differs from the channel count.');

% These are the preprocessing settings used by the Manoj dataset builder.
winSec = [-0.250 0.500];
bpFreq = [5 50];
bpOrder = 4;
assert(Tmodel==round(diff(winSec)*FsModel)+1, ...
    'Dataset dimensions do not match the expected Manoj epoch window.');

%% Recover the actual channel order from the source event metadata
% The Step4 dataset preserves event channel order but does not save labels.
% Verify all source runs contributing rows; do not borrow another model's
% normalization or assume its channel order matches this training dataset.
bases = unique([string(D.base_train(:)); string(D.base_val(:)); ...
    string(D.base_test(:))],'stable');
assert(~isempty(bases) && all(strlength(bases)>0), ...
    'Dataset has empty source run identifiers.');
chanLabels = {};
referenceKeys = strings(0,1);
channelMetadataFiles = strings(numel(bases),1);
fprintf('Checking training channel order across %d contributing runs...\n',numel(bases));
for ii = 1:numel(bases)
    eventFile = fullfile(opts.eventRoot,[char(bases(ii)) '_spike_events.mat']);
    if ~isfile(eventFile)
        eventFile = fullfile(opts.eventRoot,[char(bases(ii)) '_nospike_events.mat']);
    end
    assert(isfile(eventFile),'Source event MAT is missing for a dataset run:\n%s',eventFile);
    E = load(eventFile,'metas');
    assert(isfield(E,'metas') && isfield(E.metas,'chanLabels'), ...
        'Source event MAT lacks metas.chanLabels:\n%s',eventFile);
    labels = strtrim(string(E.metas.chanLabels(:)));
    keys = upper(regexprep(labels,'\s+',''));
    assert(numel(labels)==Cmodel && all(strlength(keys)>0) && ...
        numel(unique(keys))==Cmodel, ...
        'Source event channel labels are incomplete or duplicated:\n%s',eventFile);
    if isempty(chanLabels)
        chanLabels = cellstr(labels);
        referenceKeys = keys;
    else
        assert(isequal(keys,referenceKeys), ...
            ['Channel order varies across the source runs. Stop here and ', ...
            'audit/rebuild the dataset before deploying:\n%s'],eventFile);
    end
    channelMetadataFiles(ii) = string(eventFile);
end

%% Bundle fields recognized by SpikeScout's model loader
spikeScoutMeta = struct();
spikeScoutMeta.mu = mu;
spikeScoutMeta.sig = sig;
spikeScoutMeta.FsModel = FsModel;
spikeScoutMeta.Cmodel = Cmodel;
spikeScoutMeta.Tmodel = Tmodel;
spikeScoutMeta.chanLabels = chanLabels;
spikeScoutMeta.winSec = winSec;
spikeScoutMeta.bpFreq = bpFreq;
spikeScoutMeta.bpOrder = bpOrder;
spikeScoutMeta.sourceDatasetFile = opts.datasetFile;
spikeScoutMeta.packedFromModelFile = opts.modelFile;
spikeScoutMeta.packedOn = datestr(now);
spikeScoutMeta.selectedEpoch = double(M.bestEpoch);
spikeScoutMeta.channelOrderPolicy = 'Actual source-event training order, verified across contributing runs.';
spikeScoutMeta.channelMetadataFiles = cellstr(channelMetadataFiles);
spikeScoutMeta.note = ['Self-contained Manoj hard-negative CNN; selected ', ...
    'bestNet plus matching training preprocessing metadata.'];

B = struct();
B.bestNet = M.bestNet;
B.bestEpoch = M.bestEpoch;
B.spikeScoutMeta = spikeScoutMeta;
B.mu = mu;
B.sig = sig;
B.FsModel = FsModel;
B.Cmodel = Cmodel;
B.Tmodel = Tmodel;
B.chanLabels = chanLabels;
B.datasetFile = opts.datasetFile;
B.winSec = winSec;
B.bpFreq = bpFreq;
if isfield(M,'opts')
    B.trainingOptions = M.opts;
end

if isempty(opts.outModelFile)
    stamp = datestr(now,'yyyymmdd_HHMMSS');
    outModelFile = fullfile(fileparts(opts.modelFile), ...
        ['DL_ManojHardNegative_SpikeScoutBundle_' stamp '.mat']);
else
    outModelFile = char(opts.outModelFile);
end
assert(~isfile(outModelFile), ...
    'Output already exists; choose a new bundle filename:\n%s',outModelFile);
assert(isfolder(fileparts(outModelFile)), ...
    'Bundle output folder does not exist:\n%s',fileparts(outModelFile));
save(outModelFile,'-struct','B','-v7.3');

V = load(outModelFile,'spikeScoutMeta','bestEpoch');
assert(V.bestEpoch==M.bestEpoch && isequal(V.spikeScoutMeta.mu,mu) && ...
    isequal(V.spikeScoutMeta.sig,sig) && ...
    isequal(V.spikeScoutMeta.chanLabels,chanLabels), ...
    'Saved bundle verification failed.');

fprintf('\nSpikeScout bundle saved:\n%s\n',outModelFile);
fprintf('Selected epoch %d | C=%d | T=%d | Fs=%.3f Hz\n', ...
    M.bestEpoch,Cmodel,Tmodel,FsModel);
fprintf('Verified channel order across %d source runs.\n',numel(bases));
fprintf('Select this new DL_ManojHardNegative_SpikeScoutBundle file in SpikeScout.\n');
end
