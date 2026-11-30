function outFile = Step12m_Add_NormalizationC_MetadataAliases(modelFile, outFile, datasetFileOverride)
% Add metadata aliases to a fresh C model copy without loading the network.
% This is metadata compatibility only. The inference runner must implement
% Normalization C using SpikeScout_Predict_Run_C or its equivalent.
% datasetFileOverride can relocate the dataset but must retain its filename.

assert(isfile(modelFile), 'Model file not found: %s', modelFile);
if nargin < 2 || strlength(string(outFile)) == 0
    [folder, name] = fileparts(char(modelFile));
    outFile = fullfile(folder, [name '_metadata.mat']);
end
if nargin < 3
    datasetFileOverride = '';
end
outFile = char(outFile);
assert(~isfile(outFile), 'Output already exists. Choose a fresh output filename.');
outFolder = fileparts(outFile);
assert(isempty(outFolder) || isfolder(outFolder), 'Output folder does not exist: %s', outFolder);
working = [outFile '.building.mat'];
assert(~isfile(working), 'A staging file already exists: %s', working);

info = whos('-file', modelFile);
names = {info.name};
assert(ismember('spikeScoutMeta', names), 'The model does not contain spikeScoutMeta.');
wanted = {'opts', 'spikeScoutMeta', 'normalizationC'};
wanted = wanted(ismember(wanted, names));
M = load(modelFile, wanted{:});
meta = M.spikeScoutMeta;
assert(isstruct(meta) && isscalar(meta), 'spikeScoutMeta must be a scalar struct.');
required = {'normalization', 'preprocessSpec', 'chanLabels', 'FsModel', ...
    'Cmodel', 'Tmodel', 'windowSec', 'classOrder', 'requiredPredictor'};
assert(all(isfield(meta, required)), 'The model is missing required Normalization C metadata.');
assert(isstruct(meta.normalization) && isscalar(meta.normalization) && ...
    isfield(meta.normalization, 'version') && ...
    strcmp(meta.normalization.version, 'run_type_robust_v1'), ...
    'Expected run_type_robust_v1 normalization metadata.');
if isfield(M, 'normalizationC')
    assert(isstruct(M.normalizationC) && isscalar(M.normalizationC) && ...
        isfield(M.normalizationC, 'version') && ...
        strcmp(M.normalizationC.version, 'run_type_robust_v1'), ...
        'Top-level normalizationC metadata has a different version.');
end
assert(strcmp(meta.requiredPredictor, 'SpikeScout_Predict_Run_C'), ...
    'The model metadata does not declare the Normalization C predictor.');
assert(isequal(meta.classOrder, [0 1]), 'Expected class order [no-spike spike] = [0 1].');
assert(isscalar(meta.FsModel) && isequal(double(meta.FsModel), 200) && ...
    isscalar(meta.Cmodel) && isequal(double(meta.Cmodel), 306) && ...
    isscalar(meta.Tmodel) && isequal(double(meta.Tmodel), 151) && ...
    isequal(double(meta.windowSec), [-0.25 0.5]), ...
    'Expected 306 channels, 200 Hz, and 151 samples over -250 to +500 ms.');
labels = string(meta.chanLabels(:));
keys = regexprep(upper(strtrim(labels)), '\s+', '');
assert(numel(labels) == 306 && all(~ismissing(keys) & strlength(keys) > 0) && ...
    numel(unique(keys)) == 306 && ...
    all(~cellfun(@isempty, regexp(cellstr(keys), '^MEG\d{3}[123]$', 'once'))) && ...
    nnz(endsWith(keys, '1')) == 102 && nnz(endsWith(keys, '2') | endsWith(keys, '3')) == 204, ...
    'The saved sensor order must contain 306 unique Neuromag MEG labels.');
spec = meta.preprocessSpec;
assert(isstruct(spec) && isscalar(spec) && ...
    all(isfield(spec, {'Fs', 'bpFreq', 'bpOrder', 'lineNoiseMethod', 'lineFrequency'})) && ...
    isequal(double(spec.Fs), 200) && isequal(double(spec.bpOrder), 4) && ...
    (isequal(double(spec.bpFreq), [1 70]) || isequal(double(spec.bpFreq), [5 50])) && ...
    any(strcmp(spec.lineNoiseMethod, {'none', 'dft', 'notch'})), ...
    'The preprocessing metadata is unsupported or incomplete.');

if isfield(M, 'opts')
    opts = M.opts;
    assert(isstruct(opts) && isscalar(opts), 'Saved opts must be a scalar struct.');
else
    opts = struct();
end
sourcePath = '';
if isfield(meta, 'sourceDatasetFile') && valid_path(meta.sourceDatasetFile)
    sourcePath = char(meta.sourceDatasetFile);
elseif isfield(opts, 'reviewerDatasetFile') && valid_path(opts.reviewerDatasetFile)
    sourcePath = char(opts.reviewerDatasetFile);
end
assert(~isempty(sourcePath), 'Neither sourceDatasetFile nor reviewerDatasetFile provides a dataset path.');
if isfield(opts, 'reviewerDatasetFile') && valid_path(opts.reviewerDatasetFile)
    assert(strcmp(dataset_name(sourcePath), dataset_name(opts.reviewerDatasetFile)), ...
        'Saved model metadata and training options name different datasets.');
end
datasetFile = sourcePath;
if strlength(string(datasetFileOverride)) > 0
    assert(valid_path(datasetFileOverride) && ...
        strcmp(dataset_name(datasetFileOverride), dataset_name(sourcePath)), ...
        'The dataset override must retain the exact original dataset filename.');
    datasetFile = char(datasetFileOverride);
end

Cmodel = meta.Cmodel;
FsModel = meta.FsModel;
Tmodel = meta.Tmodel;
chanLabels = meta.chanLabels;
preprocessSpec = meta.preprocessSpec;
windowSec = meta.windowSec;
opts.datasetFile = datasetFile;

[ok, message] = copyfile(modelFile, working);
assert(ok, 'Could not stage a model copy: %s', message);
save(working, 'Cmodel', 'FsModel', 'Tmodel', 'chanLabels', ...
    'preprocessSpec', 'windowSec', 'datasetFile', 'opts', '-append');
V = load(working, 'Cmodel', 'FsModel', 'Tmodel', 'chanLabels', ...
    'preprocessSpec', 'windowSec', 'datasetFile', 'opts');
assert(isequal(V.Cmodel, Cmodel) && isequal(V.FsModel, FsModel) && ...
    isequal(V.Tmodel, Tmodel) && isequal(V.chanLabels, chanLabels) && ...
    isequaln(V.preprocessSpec, preprocessSpec) && isequal(V.windowSec, windowSec) && ...
    strcmp(V.datasetFile, datasetFile) && strcmp(V.opts.datasetFile, datasetFile), ...
    'Staged metadata verification failed.');
assert(~isfile(outFile), 'The final destination appeared during packaging.');
[ok, message] = movefile(working, outFile);
assert(ok, 'Could not finalize the model copy: %s', message);
fprintf('Saved metadata aliases to %s\n', outFile);
fprintf('Dataset alias: %s\n', datasetFile);
fprintf('The dataset path must resolve on the computer running the app if its runner requires it.\n');
fprintf('Metadata aliases only; inference runner must implement Normalization C.\n');
end

function name = dataset_name(path)
path = strrep(char(path), '\', '/');
[~, stem, extension] = fileparts(path);
name = [stem extension];
end

function tf = valid_path(value)
text = string(value);
tf = isscalar(text) && ~ismissing(text) && strlength(strtrim(text)) > 0;
end