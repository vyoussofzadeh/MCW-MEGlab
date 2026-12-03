function outModelFile = SpikeScout_Pack_Model_Metadata(modelFile, datasetFile, outModelFile)
%% ------------------------------------------------------------------------
% SpikeScout_Pack_Model_Metadata.m
%
% Create a self-contained SpikeScout model MAT by embedding the preprocessing
% metadata required for deployment: mu, sig, FsModel, Cmodel, Tmodel, and
% optional channel labels. The deployed runner can then classify raw FIF data
% without needing the original training dataset MAT path.
%
% Usage:
%   outModelFile = SpikeScout_Pack_Model_Metadata(modelFile, datasetFile)
%   outModelFile = SpikeScout_Pack_Model_Metadata(modelFile, datasetFile, outModelFile)
% -------------------------------------------------------------------------

if nargin < 1 || isempty(modelFile)
    [f,p] = uigetfile({'*.mat','MAT files (*.mat)'}, 'Choose trained SpikeScout model MAT');
    if isequal(f,0), outModelFile = ''; return; end
    modelFile = fullfile(p,f);
end
if nargin < 2 || isempty(datasetFile)
    [f,p] = uigetfile({'*.mat','MAT files (*.mat)'}, 'Choose training dataset MAT with mu/sig/Fs');
    if isequal(f,0), outModelFile = ''; return; end
    datasetFile = fullfile(p,f);
end
if nargin < 3 || isempty(outModelFile)
    [mp, mb, me] = fileparts(modelFile);
    outModelFile = fullfile(mp, [mb '_SpikeScoutBundle' me]);
end

if exist(modelFile, 'file') ~= 2
    error('Model file not found:\n%s', modelFile);
end
if exist(datasetFile, 'file') ~= 2
    error('Dataset file not found:\n%s', datasetFile);
end

fprintf('Loading model:\n%s\n', modelFile);
M = load(modelFile);

fprintf('Reading metadata from dataset:\n%s\n', datasetFile);
[mu, sig, FsModel, Cmodel, Tmodel, chanLabels] = read_dataset_metadata(datasetFile);

spikeScoutMeta = struct();
spikeScoutMeta.mu = single(mu(:));
spikeScoutMeta.sig = single(sig(:));
spikeScoutMeta.FsModel = double(FsModel);
spikeScoutMeta.Cmodel = double(Cmodel);
spikeScoutMeta.Tmodel = double(Tmodel);
spikeScoutMeta.chanLabels = chanLabels;
spikeScoutMeta.sourceDatasetFile = datasetFile;
spikeScoutMeta.packedFromModelFile = modelFile;
spikeScoutMeta.packedOn = datestr(now);
spikeScoutMeta.note = 'SpikeScout deployment metadata: model can run without separate dataset MAT.';

M.spikeScoutMeta = spikeScoutMeta;
% Also save top-level fields for simple/older runner compatibility.
M.mu = spikeScoutMeta.mu;
M.sig = spikeScoutMeta.sig;
M.FsModel = spikeScoutMeta.FsModel;
M.Cmodel = spikeScoutMeta.Cmodel;
M.Tmodel = spikeScoutMeta.Tmodel;
if ~isempty(chanLabels)
    M.chanLabels = chanLabels;
end

fprintf('Saving bundled model:\n%s\n', outModelFile);
save(outModelFile, '-struct', 'M', '-v7.3');

fprintf('Done. Embedded C=%d | T=%d | FsModel=%.3f Hz\n', Cmodel, Tmodel, FsModel);
end

function [mu, sig, Fs, C, T, chanLabels] = read_dataset_metadata(datasetFile)
info = whos('-file', datasetFile);
names = {info.name};
chanLabels = {};

if all(ismember({'mu','sig'}, names))
    S = load(datasetFile, 'mu', 'sig');
    mu = S.mu;
    sig = S.sig;
elseif ismember('dataset', names)
    S = load(datasetFile, 'dataset');
    if isfield(S.dataset, 'mu') && isfield(S.dataset, 'sig')
        mu = S.dataset.mu;
        sig = S.dataset.sig;
    else
        error('dataset struct does not contain mu/sig.');
    end
else
    error('Dataset MAT has neither mu/sig nor dataset.mu/dataset.sig.');
end

if ismember('FsModel', names)
    S = load(datasetFile, 'FsModel');
    Fs = S.FsModel;
elseif ismember('Fs', names)
    S = load(datasetFile, 'Fs');
    Fs = S.Fs;
elseif ismember('dataset', names)
    S = load(datasetFile, 'dataset');
    if isfield(S.dataset, 'FsModel')
        Fs = S.dataset.FsModel;
    elseif isfield(S.dataset, 'Fs')
        Fs = S.dataset.Fs;
    else
        error('Cannot determine Fs/FsModel from dataset struct.');
    end
else
    error('Cannot determine FsModel from dataset MAT.');
end

if ismember('X_train', names)
    infoX = info(strcmp(names, 'X_train'));
    C = infoX.size(2);
    T = infoX.size(3);
elseif ismember('dataset', names)
    S = load(datasetFile, 'dataset');
    if isfield(S.dataset, 'X_train')
        C = size(S.dataset.X_train, 2);
        T = size(S.dataset.X_train, 3);
    else
        C = numel(mu);
        error('Cannot determine Tmodel because dataset.X_train is missing.');
    end
else
    C = numel(mu);
    error('Cannot determine Tmodel because X_train is missing.');
end

if ismember('chanLabels', names)
    S = load(datasetFile, 'chanLabels');
    chanLabels = S.chanLabels;
elseif ismember('dataset', names)
    S = load(datasetFile, 'dataset');
    if isfield(S.dataset, 'chanLabels')
        chanLabels = S.dataset.chanLabels;
    end
end

mu = single(mu(:));
sig = single(sig(:));
sig(sig == 0 | isnan(sig)) = 1;
mu(isnan(mu)) = 0;
Fs = double(Fs(1));
C = double(C);
T = double(T);
end