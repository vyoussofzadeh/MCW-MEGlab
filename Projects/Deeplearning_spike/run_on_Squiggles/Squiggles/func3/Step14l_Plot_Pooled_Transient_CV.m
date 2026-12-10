function fig = Step14l_Plot_Pooled_Transient_CV(results)
% Plot ROC and precision-recall curves from saved out-of-fold predictions.
% Pass the R returned by the CV runner or the path to analysis_results.mat.
if nargin < 1 || isempty(results)
    results = ['/data/MEG/Research/SpikeDetection/DL_model/' ...
        'cv_Pooled_Transient_4Train_1Test/analysis_results.mat'];
end
if isstruct(results)
    R = results;
    outDir = R.OutDir;
else
    resultsFile = char(results);
    assert(isfile(resultsFile), 'CV results were not found: %s', resultsFile);
    S = load(resultsFile, 'R');
    R = S.R;
    outDir = fileparts(resultsFile);
    if isempty(outDir), outDir = pwd; end
end

scores = R.OutOfFold;
metrics = sortrows(R.FoldMetrics, 'Fold');
folds = metrics.Fold;
assert(~isempty(folds) && isequal(unique(scores.Fold), folds) && ...
    numel(unique(scores.EventUID)) == height(scores) && ...
    all(ismember(scores.Label, [0 1])) && ...
    all(isfinite(scores.ModelP) & scores.ModelP >= 0 & scores.ModelP <= 1), ...
    'Expected one valid held-out score per window from the saved folds.');
assert(isfolder(outDir), 'The CV output folder does not exist: %s', outDir);

curves = cell(numel(folds), 1);
for k = 1:numel(folds)
    take = scores.Fold == folds(k);
    label = scores.Label(take);
    assert(nnz(take) == metrics.TestWindows(k) && ...
        nnz(label == 1) == metrics.MarkedTransient(k) && ...
        nnz(label == 0) == metrics.ReferenceNegative(k), ...
        'Saved counts and predictions differ in fold %d.', folds(k));
    [curves{k}, ap, auc] = fold_curves(label, scores.ModelP(take));
    assert(abs(ap - metrics.AveragePrecision(k)) < 1e-10 && ...
        abs(auc - metrics.AUROC(k)) < 1e-10, ...
        'The ROC and precision-recall points do not reproduce fold %d metrics.', folds(k));
end

showMean = numel(folds) > 1;
if showMean
    M = mean_fold_curves(curves);
    assert(abs(trapz(M.FPR, M.TPR) - mean(metrics.AUROC)) < 1e-10 && ...
        abs(trapz(M.Recall, M.Precision) - mean(metrics.AveragePrecision)) < 1e-10, ...
        'The mean curves do not reproduce the mean fold AUROC and AP.');
end

study = 'Patient-grouped cross-validation';
if isfield(R, 'SplitUnit') && strcmp(R.SplitUnit, 'event')
    study = 'Event-based cross-validation';
end
fig = figure('Name', study, 'Color', 'w', 'Position', [100 100 1080 540]);
layout = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(layout, study, 'FontWeight', 'bold', 'FontSize', 17);
subtitle(layout, sprintf('%d folds scored  |  %d patients  |  %d held-out windows', ...
    numel(folds), numel(unique(scores.Subject)), height(scores)));

rocAx = nexttile(layout);
prAx = nexttile(layout);
set([rocAx prAx], 'XLim', [0 1], 'YLim', [0 1], ...
    'XTick', 0:0.2:1, 'YTick', 0:0.2:1, 'FontSize', 11, ...
    'XGrid', 'on', 'YGrid', 'on', 'GridAlpha', 0.16, 'Box', 'off');
hold(rocAx, 'on')
hold(prAx, 'on')

referenceColor = [0.40 0.45 0.49];
plot(rocAx, [0 1], [0 1], '--', 'Color', referenceColor, 'LineWidth', 1);
prevalence = mean(scores.Label);
yline(prAx, prevalence, '--', sprintf('Positive prevalence %.1f%%', 100*prevalence), ...
    'Color', referenceColor, 'LabelHorizontalAlignment', 'left');

palette = [0 114 178; 213 94 0; 0 135 105; 166 81 147; 57 62 69] / 255;
rocLines = gobjects(numel(folds), 1);
for k = 1:numel(folds)
    C = curves{k};
    color = palette(k,:);
    if showMean, color = 0.48 + 0.52*color; end
    rocLines(k) = plot(rocAx, C.FPR, C.Recall, 'Color', color, 'LineWidth', 1.35);
    % The precision on each interval is the value at its right endpoint.
    % This step convention gives the same area as the reported AP.
    prRecall = reshape([C.Recall(1:end-1), C.Recall(2:end)].', [], 1);
    plot(prAx, prRecall, repelem(C.Precision,2), 'Color', color, 'LineWidth', 1.35);
end

title(rocAx, 'ROC', 'FontWeight', 'bold')
title(prAx, 'Precision-recall', 'FontWeight', 'bold')
subtitle(rocAx, metric_text('AUROC', metrics.AUROC))
subtitle(prAx, metric_text('AP', metrics.AveragePrecision))
xlabel(rocAx, 'False-positive rate')
ylabel(rocAx, 'True-positive rate')
xlabel(prAx, 'Recall')
ylabel(prAx, 'Precision')
labels = compose("Fold %d", folds);
if showMean
    meanColor = [0.09 0.17 0.25];
    meanROC = plot(rocAx, M.FPR, M.TPR, 'Color', meanColor, 'LineWidth', 2.7);
    plot(prAx, M.Recall, M.Precision, 'Color', meanColor, 'LineWidth', 2.7);
    rocLines = [meanROC; rocLines];
    labels = ["Mean across folds"; labels(:)];
end
key = legend(rocAx, rocLines, labels, ...
    'Orientation', 'horizontal', 'Box', 'off');
key.Layout.Tile = 'south';

pngFile = fullfile(outDir, 'cv_roc_precision_recall.png');
pdfFile = fullfile(outDir, 'cv_roc_precision_recall.pdf');
exportgraphics(layout, pngFile, 'Resolution', 300, 'BackgroundColor', 'white');
exportgraphics(layout, pdfFile, 'ContentType', 'vector', 'BackgroundColor', 'white');
fprintf('Saved %s\nSaved %s\n', pngFile, pdfFile);
end

function [C, ap, auc] = fold_curves(label, probability)
assert(any(label == 1) && any(label == 0), 'Each test fold needs both classes.');
[sorted, order] = sort(probability, 'descend');
last = [find(diff(sorted) ~= 0); numel(sorted)];
truePositive = cumsum(label(order) == 1);
truePositive = truePositive(last);
C.Recall = [0; truePositive / nnz(label == 1)];
C.Precision = truePositive ./ last;
C.FPR = [0; (last - truePositive) / nnz(label == 0)];
ap = sum(C.Precision .* diff(C.Recall));
auc = trapz(C.FPR, C.Recall);
end

function M = mean_fold_curves(curves)
% Use all fold breakpoints so the mean curves retain the mean metric areas.
fprByFold = cellfun(@(C) C.FPR, curves, 'UniformOutput', false);
recallByFold = cellfun(@(C) C.Recall, curves, 'UniformOutput', false);
fpr = unique(vertcat(fprByFold{:}));
recall = unique(vertcat(recallByFold{:}));
before = zeros(numel(fpr), numel(curves));
after = before;
precision = zeros(numel(recall) - 1, numel(curves));
for k = 1:numel(curves)
    C = curves{k};
    [foldFPR, first] = unique(C.FPR, 'first');
    [~, last] = unique(C.FPR, 'last');
    firstTPR = C.Recall(first);
    lastTPR = C.Recall(last);
    [atKnot, knot] = ismember(fpr, foldFPR);
    before(atKnot,k) = firstTPR(knot(atKnot));
    after(atKnot,k) = lastTPR(knot(atKnot));

    % Preserve each ROC's vertical steps and interpolate between them.
    between = fpr(~atKnot);
    if ~isempty(between)
        prior = interp1(foldFPR, (1:numel(foldFPR))', between, 'previous');
        weight = (between - foldFPR(prior)) ./ (foldFPR(prior+1) - foldFPR(prior));
        tpr = lastTPR(prior) + weight .* (firstTPR(prior+1) - lastTPR(prior));
        before(~atKnot,k) = tpr;
        after(~atKnot,k) = tpr;
    end

    % Precision comes from the threshold that advances recall to the endpoint.
    advances = diff(C.Recall) > 0;
    foldRecall = [0; C.Recall([false; advances])];
    foldPrecision = C.Precision(advances);
    interval = interp1(foldRecall, (0:nnz(advances))', recall(2:end), 'next');
    precision(:,k) = foldPrecision(interval);
end
M.FPR = repelem(fpr,2);
M.TPR = reshape([mean(before,2), mean(after,2)].', [], 1);
M.Recall = reshape([recall(1:end-1), recall(2:end)].', [], 1);
M.Precision = repelem(mean(precision,2),2);
end

function label = metric_text(name, values)
label = sprintf('%s %.3f', name, mean(values));
if numel(values) > 1
    label = sprintf('%s %.3f %s %.3f across folds', name, mean(values), char(177), std(values));
end
end
