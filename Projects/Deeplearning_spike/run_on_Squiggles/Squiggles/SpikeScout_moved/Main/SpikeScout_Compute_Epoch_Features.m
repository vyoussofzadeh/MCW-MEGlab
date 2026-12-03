function F = SpikeScout_Compute_Epoch_Features(X)
%% SpikeScout_Compute_Epoch_Features
% Compute the Step15 feature-only and CNN+feature-fusion epoch features.

if ~isnumeric(X) || ndims(X) ~= 3
    error('X must be a numeric B x C x T epoch array.');
end

B = size(X,1);
C = size(X,2);
T = size(X,3);
if B < 1 || C < 1 || T < 3
    error('X must contain at least one epoch, one channel, and three samples.');
end

X = single(X);
center = floor(T/2) + 1;
centerWin = max(1, center-10):min(T, center+10);

absX = abs(X);
gfp = reshape(sqrt(mean(X.^2, 2)), [B T]);
peakGfp = max(gfp, [], 2);
centerGfp = max(gfp(:, centerWin), [], 2);

maxAbs = reshape(max(max(absX, [], 2), [], 3), [B 1]);
centerMaxAbs = reshape(max(max(absX(:,:,centerWin), [], 2), [], 3), [B 1]);

peakPerChan = reshape(max(absX, [], 3), [B C]);
top1 = max(peakPerChan, [], 2);
sortedPeak = sort(peakPerChan, 2, 'descend');
top5Mean = mean(sortedPeak(:,1:min(5,C)), 2);
top20Mean = mean(sortedPeak(:,1:min(20,C)), 2);
medianPeak = median(peakPerChan, 2, 'omitnan');
spatialFocus = top5Mean ./ (top20Mean + eps);
peakToMedian = top1 ./ (medianPeak + eps);

extent20 = sum(peakPerChan >= 0.20 .* top1, 2);
extent35 = sum(peakPerChan >= 0.35 .* top1, 2);

d1 = diff(X, 1, 3);
slopeEnergy = reshape(max(mean(abs(d1), 2), [], 3), [B 1]);
slopeWin = max(1,center-10):min(T-1,center+10);
centerSlope = reshape(max(mean(abs(d1(:,:,slopeWin)), 2), [], 3), [B 1]);

halfWidth = estimate_half_width(gfp, peakGfp);
kurtVal = epoch_kurtosis(X);

F = table(peakGfp(:), centerGfp(:), maxAbs(:), centerMaxAbs(:), ...
    spatialFocus(:), peakToMedian(:), extent20(:), extent35(:), ...
    slopeEnergy(:), centerSlope(:), halfWidth(:), kurtVal(:), ...
    'VariableNames', {'PeakGFP','CenterGFP','MaxAbs','CenterMaxAbs', ...
    'SpatialFocus','PeakToMedian','Extent20','Extent35','SlopeEnergy', ...
    'CenterSlope','HalfWidthSamples','Kurtosis'});
end

function hw = estimate_half_width(gfp, peakGfp)
B = size(gfp,1);
hw = nan(B,1);
for ii = 1:B
    [pk, idx] = max(gfp(ii,:));
    if ~isfinite(pk) || pk <= 0
        continue;
    end
    threshold = 0.5 * peakGfp(ii);
    left = idx;
    while left > 1 && gfp(ii,left) >= threshold
        left = left - 1;
    end
    right = idx;
    while right < size(gfp,2) && gfp(ii,right) >= threshold
        right = right + 1;
    end
    hw(ii) = right - left + 1;
end
end

function k = epoch_kurtosis(X)
B = size(X,1);
X2 = reshape(X, B, []);
mu = mean(X2, 2, 'omitnan');
xc = X2 - mu;
variance = mean(xc.^2, 2, 'omitnan');
fourth = mean(xc.^4, 2, 'omitnan');
k = fourth ./ (variance.^2 + eps);
end
