%% ------------------------------------------------------------------------
% Step10_Build_Template_Library_From_Reviewed_Mats.m
%
% Build GFP template library from reviewed spike/no-spike event MAT files.
%
% Input:
%   <reviewRoot>/<Rater>/*_spike_events.mat
%   <reviewRoot>/<Rater>/*_nospike_events.mat
%
% Output:
%   template_library_gfp.mat
% -------------------------------------------------------------------------

clc; clear;

%% ======================== USER SETTINGS =================================

reviewRoot = '/MEG_data/AHW_SpikeAnalysis/Processed/Spike-NoSpike_Mat_files_candidateRejected';

outFile = fullfile(reviewRoot, 'template_library_gfp.mat');

raters = {'Adi','Josh','Manoj','Pradeep'};

expectedNTime = 306;
expectedNChan = 306;

% Build templates on the same central window used by the DL model.
Fs = 200;
origWinSec = [-0.500 1.025];
templateWinSec = [-0.250 0.500];

tOrig = origWinSec(1):1/Fs:origWinSec(2);
cropIdx = find(tOrig >= templateWinSec(1) & tOrig <= templateWinSec(2));
tTemplate = tOrig(cropIdx);

% Keep the library compact.
maxSpikeEvents = 5000;
maxNoSpikeEvents = 5000;

nClustersSpike = 12;
nClustersNoSpike = 12;

rng(20260624);

%% ======================== COLLECT EVENTS =================================

Gspike = [];
Gnospike = [];

InfoSpike = {};
InfoNoSpike = {};

for rr = 1:numel(raters)

    rater = raters{rr};
    raterDir = fullfile(reviewRoot, rater);

    if ~exist(raterDir, 'dir')
        warning('Missing rater dir: %s', raterDir);
        continue;
    end

    spikeFiles = dir(fullfile(raterDir, '*_spike_events.mat'));
    noFiles    = dir(fullfile(raterDir, '*_nospike_events.mat'));

    fprintf('\nRater %s: spike files=%d | no-spike files=%d\n', ...
        rater, numel(spikeFiles), numel(noFiles));

    [Gspike, InfoSpike] = collect_from_files( ...
        spikeFiles, Gspike, InfoSpike, rater, cropIdx, expectedNTime, expectedNChan, 1);

    [Gnospike, InfoNoSpike] = collect_from_files( ...
        noFiles, Gnospike, InfoNoSpike, rater, cropIdx, expectedNTime, expectedNChan, 0);
end

fprintf('\nCollected GFP events:\n');
fprintf('  spike:    %d\n', size(Gspike,1));
fprintf('  no-spike: %d\n', size(Gnospike,1));

if isempty(Gspike)
    error('No spike GFP events collected.');
end
if isempty(Gnospike)
    warning('No no-spike GFP events collected.');
end

%% ======================== SUBSAMPLE ======================================

if size(Gspike,1) > maxSpikeEvents
    idx = randperm(size(Gspike,1), maxSpikeEvents);
    Gspike = Gspike(idx,:);
    InfoSpike = InfoSpike(idx,:);
end

if size(Gnospike,1) > maxNoSpikeEvents
    idx = randperm(size(Gnospike,1), maxNoSpikeEvents);
    Gnospike = Gnospike(idx,:);
    InfoNoSpike = InfoNoSpike(idx,:);
end

%% ======================== CLUSTER TEMPLATES ==============================

fprintf('\nClustering spike templates...\n');
[spikeTemplates, spikeClusterId] = make_templates(Gspike, nClustersSpike);

fprintf('Clustering no-spike templates...\n');
[noSpikeTemplates, noSpikeClusterId] = make_templates(Gnospike, nClustersNoSpike);

%% ======================== SAVE ===========================================

templateLib = struct();
templateLib.kind = 'GFP_template_library';
templateLib.reviewRoot = reviewRoot;
templateLib.created = datestr(now);
templateLib.raters = raters;
templateLib.Fs = Fs;
templateLib.origWinSec = origWinSec;
templateLib.templateWinSec = templateWinSec;
templateLib.tTemplate = tTemplate;
templateLib.cropIdx = cropIdx;

templateLib.spikeTemplates = spikeTemplates;
templateLib.noSpikeTemplates = noSpikeTemplates;

templateLib.Gspike = Gspike;
templateLib.Gnospike = Gnospike;

templateLib.spikeClusterId = spikeClusterId;
templateLib.noSpikeClusterId = noSpikeClusterId;

templateLib.InfoSpike = InfoSpike;
templateLib.InfoNoSpike = InfoNoSpike;

templateLib.nClustersSpike = size(spikeTemplates,1);
templateLib.nClustersNoSpike = size(noSpikeTemplates,1);

save(outFile, 'templateLib', '-v7.3');

fprintf('\nSaved template library:\n%s\n', outFile);

%% ======================== QUICK PLOT =====================================
figure('Name','GFP Template Library');

subplot(2,1,1);
plot(tTemplate, spikeTemplates');
title('Spike GFP templates');
xlabel('Time (s)');
ylabel('Normalized GFP');
grid on;

subplot(2,1,2);
if ~isempty(noSpikeTemplates)
    plot(tTemplate, noSpikeTemplates');
else
    text(0.1, 0.5, 'No no-spike templates');
end
title('No-spike GFP templates');
xlabel('Time (s)');
ylabel('Normalized GFP');
grid on;

%% ======================== LOCAL FUNCTIONS ================================

function [G, Info] = collect_from_files(files, G, Info, rater, cropIdx, expectedNTime, expectedNChan, label)

    for k = 1:numel(files)

        fn = fullfile(files(k).folder, files(k).name);

        try
            S = load(fn, 'events', 'metas');
        catch ME
            warning('Could not load %s: %s', fn, ME.message);
            continue;
        end

        if ~isfield(S, 'events')
            warning('Missing events variable: %s', fn);
            continue;
        end

        E = S.events;

        if ndims(E) ~= 3
            warning('Events not 3D: %s', fn);
            continue;
        end

        if size(E,2) < max(cropIdx) || size(E,3) ~= expectedNChan
            warning('Unexpected size [%s] in %s', num2str(size(E)), fn);
            continue;
        end

        E = E(:, cropIdx, :);

        for ii = 1:size(E,1)
            epoch = squeeze(E(ii,:,:)); % time x chan
            gfp = compute_gfp(epoch);
            gfp = normalize_trace(gfp);

            G(end+1,:) = single(gfp(:)'); %#ok<AGROW>

            base = erase(files(k).name, {'_spike_events.mat','_nospike_events.mat'});
            Info(end+1,:) = {rater, base, fn, ii, label}; %#ok<AGROW>
        end
    end
end

function gfp = compute_gfp(epoch)
    % epoch: time x channels
    x = double(epoch);
    x = x - mean(x,2);
    gfp = sqrt(mean(x.^2, 2));
end

function y = normalize_trace(x)
    x = double(x(:));
    x = x - median(x);
    s = mad(x, 1);
    if s <= 0 || isnan(s)
        s = std(x);
    end
    if s <= 0 || isnan(s)
        s = 1;
    end
    y = x ./ s;
    y = y ./ max(norm(y), eps);
end

function [templates, clusterId] = make_templates(G, nClusters)

    if isempty(G)
        templates = [];
        clusterId = [];
        return;
    end

    nClusters = min(nClusters, size(G,1));

    if nClusters <= 1
        clusterId = ones(size(G,1),1);
        templates = mean(G,1);
        templates = normalize_rows(templates);
        return;
    end

    try
        clusterId = kmeans(double(G), nClusters, ...
            'Distance','correlation', ...
            'Replicates',5, ...
            'MaxIter',500, ...
            'Display','final');
    catch
        warning('kmeans failed; using random template subset.');
        idx = randperm(size(G,1), nClusters);
        templates = G(idx,:);
        clusterId = nan(size(G,1),1);
        return;
    end

    templates = zeros(nClusters, size(G,2), 'single');

    for c = 1:nClusters
        idx = clusterId == c;
        templates(c,:) = single(mean(G(idx,:),1));
    end

    templates = normalize_rows(templates);
end

function G = normalize_rows(G)
    G = double(G);
    for i = 1:size(G,1)
        x = G(i,:)';
        x = x - median(x);
        n = norm(x);
        if n <= 0 || isnan(n)
            n = 1;
        end
        G(i,:) = x ./ n;
    end
    G = single(G);
end