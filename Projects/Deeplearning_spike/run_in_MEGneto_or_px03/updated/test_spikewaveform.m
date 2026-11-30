%% Test signed spike waveform template from one dataset file

clear; clc;

datasetFile = '/data/MEG/Research/SpikeDetection/DL_model/dataset_DL_ready_candidateRejected_win_m250_p500_bp5_50.mat';

S = load(datasetFile);

% Pick training data
X = S.X_train;
y = S.y_train;

% Time vector
if isfield(S, 't')
    t = S.t;
elseif isfield(S, 'time')
    t = S.time;
else
    % Your window was -0.250 to +0.500 sec, 151 samples
    t = linspace(-0.250, 0.500, size(X,3));
end

% Convert labels if needed
if iscategorical(y)
    isSpike = y == 'Spike';
elseif iscellstr(y) || isstring(y)
    isSpike = strcmpi(string(y), "Spike");
else
    isSpike = y == 1;
end

Xspike = X(isSpike,:,:);

fprintf('Total epochs: %d\n', size(X,1));
fprintf('Spike epochs: %d\n', size(Xspike,1));

%% Build signed top-channel spike waveform template

peakWin     = [-0.04 0.04];    % where to search for event peak
templateWin = [-0.10 0.15];    % waveform window to extract

peakIdx = find(t >= peakWin(1) & t <= peakWin(2));
tmplIdx = find(t >= templateWin(1) & t <= templateWin(2));
tTemplate = t(tmplIdx);

nSpk = size(Xspike,1);
W = nan(nSpk, numel(tmplIdx));

for i = 1:nSpk

    Xi = squeeze(Xspike(i,:,:));   % channels x time

    % Find GFP peak near 0 ms
    gfp = sqrt(mean(Xi.^2, 1));
    [~, kRel] = max(gfp(peakIdx));
    kPeak = peakIdx(kRel);

    % Strongest channel at GFP peak
    [~, chPeak] = max(abs(Xi(:, kPeak)));

    % Signed waveform from strongest channel
    w = Xi(chPeak, tmplIdx);

    % Flip polarity so peak near 0 is positive
    [~, zeroRel] = min(abs(tTemplate));
    if w(zeroRel) < 0
        w = -w;
    end

    % Normalize
    scale = max(abs(w));
    if scale > 0
        w = w ./ scale;
    end

    W(i,:) = w;
end

spikeWaveTemplate = nanmedian(W, 1);

%% Plot

figure('Color','w');

subplot(2,1,1);
plot(tTemplate, W', 'Color', [0.75 0.75 0.75]); hold on;
plot(tTemplate, spikeWaveTemplate, 'k', 'LineWidth', 3);
xline(0, '--r');
xlabel('Time (s)');
ylabel('Normalized amplitude');
title('Signed top-channel spike waveforms');
grid on;

subplot(2,1,2);
plot(tTemplate, spikeWaveTemplate, 'k', 'LineWidth', 3);
xline(0, '--r');
xlabel('Time (s)');
ylabel('Normalized amplitude');
title('Median signed spike waveform template');
grid on;