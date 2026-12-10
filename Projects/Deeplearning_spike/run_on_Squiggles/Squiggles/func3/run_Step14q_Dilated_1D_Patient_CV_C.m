function [R, Comparison] = run_Step14q_Dilated_1D_Patient_CV_C(folds, baselineDir, outDir, variant)
% Compare a dilated CNN with the original 170 Hz patient CV.
% Pass 'wide300ms' as variant for four stride-one dilated convolutions.
%   [R,C] = run_Step14q_Dilated_1D_Patient_CV_C(1);
%   [R,C] = run_Step14q_Dilated_1D_Patient_CV_C(1:5);
% Run in Pooled_Transient_CV. Pass [] for a preview without training.

root = '/data/MEG/Research/SpikeDetection/DL_model';
if nargin < 1, folds = 1; end
if nargin < 2 || isempty(baselineDir)
    baselineDir = fullfile(root, 'cv_Pooled_Transient_4Train_1Test');
end
if nargin < 4 || isempty(variant), variant = 'last_dilation'; end
variant = string(variant);
assert(isscalar(variant) && ismember(variant, ["last_dilation","wide300ms"]), ...
    'Choose variant last_dilation or wide300ms.');
wide = variant == "wide300ms";
experiment = 'Dilated1D';
templateName = 'dilated_1d_template.mat';
if wide
    experiment = 'Wide300ms';
    templateName = 'wide_300ms_template.mat';
end
if nargin < 3 || isempty(outDir)
    outDir = fullfile(fileparts(char(baselineDir)), ['cv_Pooled_Transient_' experiment '_4Train_1Test']);
end
outDir = char(outDir);
assert(isnumeric(folds) && all(ismember(folds(:), 1:5)) && ...
    numel(unique(folds)) == numel(folds), 'Select distinct folds from 1 to 5.');

planFile = fullfile(baselineDir, 'analysis_plan.mat');
resultsFile = fullfile(baselineDir, 'analysis_results.mat');
assert(isfile(planFile) && isfile(resultsFile), ...
    'The baseline patient CV plan and results are required in %s.', char(baselineDir));
P = load(planFile, 'spec', 'SubjectPlan', 'FoldPlan', 'TuningPlan');
loaded = load(resultsFile, 'R');
B = loaded.R;
datasetFile = P.spec.DatasetFile;
settings = P.spec.Settings;
assert(strcmp(P.spec.Version, 'pooled_4train_1test_v1') && ...
    strcmp(B.DatasetFile, datasetFile) && isequaln(B.Settings, settings) && ...
    isequaln(B.SubjectPlan, P.SubjectPlan) && ...
    isequal(file_stamp(datasetFile), P.spec.DatasetStamp) && ...
    isequal(file_stamp(settings.architectureModelFile), P.spec.TemplateStamp), ...
    'The baseline plan, dataset, architecture template, and results must match.');
meta = load(datasetFile, 'preprocessSpec');
assert(isequal(meta.preprocessSpec.bpFreq, [1 70]), 'Expected the 170 Hz dataset.');

Comparison = table();
R = run_Step14i_Pooled_Transient_Subject_CV_C(datasetFile, outDir, [], settings, "patient");
assert(isequaln(R.SubjectPlan, P.SubjectPlan) && isequaln(R.FoldPlan, P.FoldPlan) && ...
    isequaln(R.TuningPlan, P.TuningPlan), ...
    'The patient assignments or split counts differ from baseline CV.');
fprintf('Patient assignments and split counts match the baseline.\n');
if isempty(folds), return; end
assert(all(ismember(folds(:), B.FoldMetrics.Fold)), ...
    'Baseline results are required for every requested fold.');

if ~isfolder(outDir), mkdir(outDir); end
lockPath = fullfile(outDir, '.dilated_1d_in_progress');
lock = javaObject('java.io.File', lockPath);
assert(lock.mkdir(), 'The experiment is already running, or a prior lock remains: %s', lockPath);
releaseLock = onCleanup(@() rmdir(lockPath)); %#ok<NASGU>

templateFile = fullfile(outDir, templateName);
prepare_template(settings.architectureModelFile, templateFile, wide);
settings.architectureModelFile = templateFile;
R = run_Step14i_Pooled_Transient_Subject_CV_C(datasetFile, outDir, folds, settings, "patient");

current = load(fullfile(outDir, 'analysis_plan.mat'), 'spec');
assert(isequaln(current.spec.Ledger, P.spec.Ledger) && ...
    isequaln(rmfield(R.Settings, 'architectureModelFile'), rmfield(B.Settings, 'architectureModelFile')), ...
    'The experiments differ in their event assignments or training settings.');
M = R.FoldMetrics;
referenceRows = B.OutOfFold(ismember(B.OutOfFold.Fold, M.Fold), :);
assert(isequaln(removevars(referenceRows, 'ModelP'), removevars(R.OutOfFold, 'ModelP')), ...
    'The held-out scores do not cover the same events in the same order.');
[found, baseRows] = ismember(M.Fold, B.FoldMetrics.Fold);
assert(all(found), 'Baseline metrics are missing for a completed fold.');
F = B.FoldMetrics(baseRows, :);
Comparison = table(M.Fold, M.TestPatients, M.TestWindows, F.TrainingEpochs, M.TrainingEpochs, ...
    F.AveragePrecision, M.AveragePrecision, M.AveragePrecision - F.AveragePrecision, ...
    F.AUROC, M.AUROC, M.AUROC - F.AUROC, 'VariableNames', ...
    {'Fold','TestPatients','TestWindows','BaselineEpochs','DilatedEpochs', ...
     'BaselineAP','DilatedAP','DeltaAP','BaselineAUROC','DilatedAUROC','DeltaAUROC'});
writetable(Comparison, fullfile(outDir, 'paired_fold_metrics.csv'));
disp(Comparison)
fprintf('Across %d matched folds, mean AP %.3f vs %.3f and mean AUROC %.3f vs %.3f (dilated vs baseline).\n', ...
    height(Comparison), mean(Comparison.DilatedAP), mean(Comparison.BaselineAP), ...
    mean(Comparison.DilatedAUROC), mean(Comparison.BaselineAUROC));
end

function prepare_template(baseFile, outFile, wide)
spec = struct('Version', 1, 'SourceFile', baseFile, 'SourceStamp', file_stamp(baseFile), ...
    'DilationFactors', [1 1 3]);
if wide
    spec.Version = 2;
    spec.KernelWidths = [5 5 5 5];
    spec.DilationFactors = [1 2 4 8];
    spec.FilterCounts = [64 128 128 128];
    spec.ReceptiveFieldSamples = 1 + sum((spec.KernelWidths - 1) .* spec.DilationFactors);
    assert(spec.ReceptiveFieldSamples == 61, 'Expected a 61-sample local receptive field.');
end
if isfile(outFile)
    saved = load(outFile, 'spec');
    assert(isfield(saved, 'spec') && isequaln(saved.spec, spec), ...
        'Existing template uses a different baseline or dilation. Choose a new output folder.');
    return
end

variables = whos('-file', baseFile);
fields = {'bestNet','netFinal','net'};
available = fields(ismember(fields, {variables.name}));
assert(~isempty(available), 'The baseline template does not contain a network.');
S = load(baseFile, available{1});
baseNet = S.(available{1});
assert(isa(baseNet, 'dlnetwork') && numel(baseNet.InputNames) == 1 && numel(baseNet.OutputNames) == 1, ...
    'Expected a single-input, single-output dlnetwork.');
baseNet = dlupdate(@gather, baseNet);
state = baseNet.State;
state.Value = cellfun(@gather, state.Value, 'UniformOutput', false);
baseNet.State = state;
layers = baseNet.Layers;
names = string({layers.Name}).';
links = [string(baseNet.Connections.Source) string(baseNet.Connections.Destination)];
expectedLinks = [names(1:end-1) names(2:end)];
conv = arrayfun(@(layer) isa(layer, 'nnet.cnn.layer.Convolution1DLayer'), layers);
convRows = find(conv);
expected = numel(convRows) == 3 && ...
    isa(layers(1), 'nnet.cnn.layer.SequenceInputLayer') && isequal(layers(1).InputSize, 306) && ...
    isa(layers(end), 'nnet.cnn.layer.SoftmaxLayer') && isequal(sortrows(links), sortrows(expectedLinks));
assert(expected, 'Expected the original sequential 306-channel 1D CNN.');
widths = arrayfun(@(row) layers(row).FilterSize, convRows);
counts = arrayfun(@(row) layers(row).NumFilters, convRows);
dilations = arrayfun(@(row) layers(row).DilationFactor, convRows);
assert(isequal(widths(:).', [7 5 3]) && isequal(counts(:).', [64 128 128]) && all(dilations == 1), ...
    'Baseline kernels, filter counts, or dilation settings differ from the expected model.');

if wide
    [layers, gradientLayerName] = build_wide_layers(layers, convRows, spec);
else
    [layers, gradientLayerName] = dilate_last_layer(layers, convRows, spec);
end

oldRng = rng;
restoreRng = onCleanup(@() rng(oldRng)); %#ok<NASGU>
rng(0, 'twister');
x = dlarray(randn(306, 3, 151, 'single'), 'CBT');
net = dlnetwork(layerGraph(layers), 'Initialize', false);
net = initialize(net, x);
if ~wide
    before = baseNet.Learnables;
    after = net.Learnables;
    assert(isequal(before(:, {'Layer','Parameter'}), after(:, {'Layer','Parameter'})) && ...
        isequal(cellfun(@size, before.Value, 'UniformOutput', false), ...
                cellfun(@size, after.Value, 'UniformOutput', false)), ...
        'The dilated architecture changed the parameter shapes or order.');
end
verify_network(net, x, gradientLayerName);

stage = [tempname(fileparts(outFile)) '.mat'];
cleanupStage = onCleanup(@() delete_if_present(stage)); %#ok<NASGU>
save(stage, 'net', 'spec', '-v7.3');
[ok, message] = movefile(stage, outFile);
assert(ok, 'Could not save the dilated template: %s', message);
if wide
    fprintf('Validated four dilated layers with a %d-sample local receptive field (300 ms at 200 Hz).\n', ...
        spec.ReceptiveFieldSamples);
else
    fprintf('Validated a final width-%d convolution with dilation %d and the original parameter shapes.\n', ...
        widths(end), spec.DilationFactors(end));
end
end

function [layers, gradientLayerName] = build_wide_layers(layers, convRows, spec)
layers = layers(:);
classes = arrayfun(@(layer) string(class(layer)), layers);
globalPool = find(ismember(classes, ["nnet.cnn.layer.GlobalAveragePooling1DLayer", ...
    "nnet.cnn.layer.GlobalMaxPooling1DLayer"]));
assert(isscalar(globalPool) && all(convRows < globalPool), ...
    'The wide model requires the baseline global pooling head after the temporal layers.');
localPool = ismember(classes, ["nnet.cnn.layer.MaxPooling1DLayer", ...
    "nnet.cnn.layer.AveragePooling1DLayer"]);
pointwise = ismember(classes, ["nnet.cnn.layer.BatchNormalizationLayer", ...
    "nnet.cnn.layer.ReLULayer", "nnet.cnn.layer.DropoutLayer"]);
featureRows = (2:globalPool-1)';
assert(all(ismember(featureRows, convRows) | localPool(featureRows) | pointwise(featureRows)), ...
    'The baseline contains an unsupported operation before global pooling.');

for k = 1:numel(convRows)
    row = convRows(k);
    layers(row) = convolution1dLayer(spec.KernelWidths(k), spec.FilterCounts(k), ...
        'Padding', 'same', 'Stride', 1, 'DilationFactor', spec.DilationFactors(k), ...
        'Name', layers(row).Name);
end
% Local pooling would change the input-sample spacing for all later kernels.
featureRows = [1; featureRows(~localPool(featureRows))];
gradientLayerName = 'wide_conv4';
layers = [layers(featureRows)
    convolution1dLayer(spec.KernelWidths(4), spec.FilterCounts(4), ...
        'Padding', 'same', 'Stride', 1, 'DilationFactor', spec.DilationFactors(4), ...
        'Name', gradientLayerName)
    batchNormalizationLayer('Name', 'wide_bn4')
    reluLayer('Name', 'wide_relu4')
    layers(globalPool:end)];
end

function [layers, gradientLayerName] = dilate_last_layer(layers, convRows, spec)
lastRow = convRows(end);
last = layers(lastRow);
assert(last.Stride == 1 && strcmp(last.PaddingMode, 'same'), ...
    'Expected the final convolution to use stride 1 and same padding.');
options = {'Name', last.Name, 'NumChannels', last.NumChannels, 'Stride', last.Stride, ...
    'Padding', last.PaddingMode, 'DilationFactor', spec.DilationFactors(end), ...
    'WeightsInitializer', last.WeightsInitializer, 'BiasInitializer', last.BiasInitializer, ...
    'WeightLearnRateFactor', last.WeightLearnRateFactor, 'BiasLearnRateFactor', last.BiasLearnRateFactor, ...
    'WeightL2Factor', last.WeightL2Factor, 'BiasL2Factor', last.BiasL2Factor};
if isprop(last, 'PaddingValue')
    options = [options {'PaddingValue', last.PaddingValue}];
end
replacement = convolution1dLayer(last.FilterSize, last.NumFilters, options{:});
replacement.Weights = last.Weights;
replacement.Bias = last.Bias;
layers(lastRow) = replacement;
gradientLayerName = replacement.Name;
end

function verify_network(net, x, layerName)
p = predict(net, x);
values = extractdata(p);
assert(strcmp(dims(p), 'CB') && isequal(size(values), [2 3]) && ...
    all(isfinite(values(:)) & values(:) >= 0 & values(:) <= 1) && ...
    all(abs(sum(values,1) - 1) < 1e-5), 'Expected two probabilities per input window.');
targets = dlarray(single([1 0 1; 0 1 0]), 'CB');
gradients = dlfeval(@model_gradients, net, x, targets);
row = string(gradients.Layer) == string(layerName) & string(gradients.Parameter) == "Weights";
gradient = extractdata(gradients.Value{row});
assert(all(isfinite(gradient(:))) && any(gradient(:) ~= 0), ...
    'The dilated convolution did not receive a finite nonzero training gradient.');
end

function gradients = model_gradients(net, x, targets)
p = forward(net, x);
loss = -mean(sum(targets .* log(p + 1e-7), 1));
gradients = dlgradient(loss, net.Learnables);
end

function stamp = file_stamp(path)
info = dir(path);
assert(isscalar(info) && ~info.isdir, 'File not found: %s', char(path));
stamp = [info.bytes info.datenum];
end

function delete_if_present(path)
if isfile(path), delete(path); end
end
