function results = Step13e_Compare_Manoj_vs_ClinicalFineTune(optsIn)
%% Step13e_Compare_Manoj_vs_ClinicalFineTune.m
% Compare the original Manoj CNN with the clinical fine-tuning result on
% the unchanged Manoj validation/test subjects.
%
% Three operating points are selected on validation only:
%   1) maximum balanced accuracy
%   2) sensitivity >= 0.80
%   3) sensitivity >= 0.90

clc;
if nargin<1 || isempty(optsIn), optsIn = struct(); end

datasetFile = ['/data/MEG/Research/SpikeDetection/DL_model/', ...
    'dataset_DL_ready_candidateRejected_ManojOnly_', ...
    'win_m250_p500_bp5_50.mat'];
hardModelFile = ['/data/MEG/Research/SpikeDetection/DL_modeloutput/', ...
    'model_outputs_gt75_bp5_50_m250_p500/', ...
    'Step12e_model_reviewer_hardnegative_ManojOnly_fromscratch.mat'];
mixedModelFile = ['/data/MEG/Research/SpikeDetection/DL_modeloutput/', ...
    'model_outputs_gt75_bp5_50_m250_p500/', ...
    'Step13c_model_ManojPlusClinical_finetuned_SpikeScoutBundle.mat'];
outDir = ['/data/MEG/Research/SpikeDetection/DL_modeloutput/', ...
    'reviewer_supervised_training/manoj_clinical_finetune_comparison'];
clinicalModelName = 'Manoj plus clinical fine-tuning';
if isfield(optsIn,'clinicalModelFile'), mixedModelFile = optsIn.clinicalModelFile; end
if isfield(optsIn,'outDir'), outDir = optsIn.outDir; end
if isfield(optsIn,'clinicalModelName'), clinicalModelName = optsIn.clinicalModelName; end

assert(isfile(datasetFile),'Missing Manoj dataset: %s',datasetFile);
assert(isfile(hardModelFile),'Missing hard-negative model: %s',hardModelFile);
assert(isfile(mixedModelFile),'Missing clinical fine-tuning model: %s',mixedModelFile);
if ~isfolder(outDir)
    mkdir(outDir);
end

D = load(datasetFile,'y_val','y_test','subject_id_test','base_test');
H = load(hardModelFile,'pVal','pTest','bestEpoch','opts');
M = load(mixedModelFile,'pVal','pTest','bestEpoch','opts','checkpointInfo');
assert_trained_checkpoint(H,hardModelFile);
assert_trained_checkpoint(M,mixedModelFile);
verify_model_evaluation_split(H,datasetFile);
verify_model_evaluation_split(M,datasetFile);
if M.bestEpoch==0 && isfield(M,'checkpointInfo') && ...
        isfield(M.checkpointInfo,'baselineIsTrained') && M.checkpointInfo.baselineIsTrained
    fprintf('Clinical fine-tuning retained its original trained Manoj baseline.\n');
end
required = {'pVal','pTest'};
for ii = 1:numel(required)
    assert(isfield(H,required{ii}),'Hard model is missing %s.',required{ii});
    assert(isfield(M,required{ii}),'Clinical model is missing %s.',required{ii});
end

yVal = double(D.y_val(:));
yTest = double(D.y_test(:));
subjectTest = string(D.subject_id_test(:));
if isfield(D,'base_test') && numel(D.base_test)==numel(yTest)
    baseTest = string(D.base_test(:));
else
    baseTest = repmat("",numel(yTest),1);
end
pHardVal = double(H.pVal(:));
pHardTest = double(H.pTest(:));
pMixedVal = double(M.pVal(:));
pMixedTest = double(M.pTest(:));

assert(numel(pHardVal)==numel(yVal) && numel(pMixedVal)==numel(yVal), ...
    'Validation prediction count mismatch.');
assert(numel(pHardTest)==numel(yTest) && numel(pMixedTest)==numel(yTest), ...
    'Test prediction count mismatch.');
assert(all(isfinite([pHardVal; pMixedVal; pHardTest; pMixedTest])) && ...
    all([pHardVal; pMixedVal; pHardTest; pMixedTest]>=0) && ...
    all([pHardVal; pMixedVal; pHardTest; pMixedTest]<=1), ...
    'Predictions must contain finite probabilities from 0 to 1.');
fprintf('Trained Manoj source epoch %d | selected clinical fine-tuning epoch %d\n', ...
    H.bestEpoch,M.bestEpoch);

thresholdGrid = (0:0.001:1)';
targetSensitivities = [0.80 0.90];
nBootstrap = 5000;
bootstrapSeed = 20261027;

modelNames = ["Manoj hard-negative CNN"; string(clinicalModelName)];
valScores = {pHardVal; pMixedVal};
testScores = {pHardTest; pMixedTest};
operatingPointNames = ["Maximum validation balanced accuracy"; ...
    "Validation sensitivity >= 0.80"; ...
    "Validation sensitivity >= 0.90"];

Metrics = table();
selectedThresholds = nan(numel(modelNames),numel(operatingPointNames));

for mm = 1:numel(modelNames)
    [selectedThresholds(mm,1),~] = select_threshold_by_ba( ...
        yVal,valScores{mm},thresholdGrid);
    for tt = 1:numel(targetSensitivities)
        selectedThresholds(mm,tt+1) = select_threshold_for_sensitivity( ...
            yVal,valScores{mm},thresholdGrid,targetSensitivities(tt));
    end

    for oo = 1:numel(operatingPointNames)
        threshold = selectedThresholds(mm,oo);
        valStats = threshold_metrics(yVal,valScores{mm},threshold);
        testStats = threshold_metrics(yTest,testScores{mm},threshold);
        subjectStats = subject_macro_metrics( ...
            yTest,testScores{mm},subjectTest,threshold);
        auroc = safe_auc_roc(yTest,testScores{mm});
        ap = average_precision(yTest,testScores{mm});

        one = table(modelNames(mm),operatingPointNames(oo),threshold, ...
            valStats.BalancedAccuracy,valStats.Sensitivity,valStats.Specificity, ...
            testStats.Accuracy,testStats.BalancedAccuracy,testStats.Sensitivity, ...
            testStats.Specificity,testStats.Precision,testStats.F1,auroc,ap, ...
            subjectStats.BalancedAccuracy,subjectStats.Sensitivity, ...
            subjectStats.Specificity,testStats.TP,testStats.FP,testStats.TN, ...
            testStats.FN,'VariableNames',{'Model','OperatingPoint', ...
            'ValidationThreshold','ValidationBalancedAccuracy', ...
            'ValidationSensitivity','ValidationSpecificity','TestAccuracy', ...
            'TestBalancedAccuracy','TestSensitivity','TestSpecificity', ...
            'TestPrecision','TestF1','TestAUROC','TestAveragePrecision', ...
            'SubjectMacroBalancedAccuracy','SubjectMacroSensitivity', ...
            'SubjectMacroSpecificity','TP','FP','TN','FN'});
        if isempty(Metrics)
            Metrics = one;
        else
            Metrics = [Metrics; one]; %#ok<AGROW>
        end
    end
end

disp(Metrics(:,{'Model','OperatingPoint','ValidationThreshold', ...
    'TestBalancedAccuracy','TestSensitivity','TestSpecificity', ...
    'TestPrecision','TestF1','TestAUROC','TestAveragePrecision', ...
    'SubjectMacroBalancedAccuracy'}));

%% Paired subject-level bootstrap at each validation-selected operating point
rng(bootstrapSeed,'twister');
BootstrapComparisons = table();
bootstrapDistributions = cell(numel(operatingPointNames),1);
for oo = 1:numel(operatingPointNames)
    [difference,ci,boot] = paired_subject_bootstrap_ba(yTest, ...
        pHardTest,selectedThresholds(1,oo), ...
        pMixedTest,selectedThresholds(2,oo),subjectTest,nBootstrap);
    bootstrapDistributions{oo} = boot;
    one = table(operatingPointNames(oo),difference,ci(1),ci(2),nBootstrap, ...
        'VariableNames',{'OperatingPoint','SubjectMacroBADifference', ...
        'CI95Lower','CI95Upper','BootstrapSamples'});
    if isempty(BootstrapComparisons)
        BootstrapComparisons = one;
    else
        BootstrapComparisons = [BootstrapComparisons; one]; %#ok<AGROW>
    end
end
fprintf('\nClinical fine-tuning minus original Manoj CNN:\n');
disp(BootstrapComparisons);

%% Save
Predictions = table((1:numel(yTest))',yTest,subjectTest,baseTest, ...
    pHardTest,pMixedTest,'VariableNames',{'EpochIndex','yTrue','Subject', ...
    'Base','HardNegativeCNN_pSpike','ClinicalFineTune_pSpike'});
for oo = 1:numel(operatingPointNames)
    suffix = sprintf('Op%d',oo);
    Predictions.(['HardNegativeCNN_' suffix]) = ...
        double(pHardTest>=selectedThresholds(1,oo));
    Predictions.(['ClinicalFineTune_' suffix]) = ...
        double(pMixedTest>=selectedThresholds(2,oo));
end

metricsCsv = fullfile(outDir,'Manoj_vs_ClinicalFineTune_Metrics.csv');
bootstrapCsv = fullfile(outDir,'Manoj_vs_ClinicalFineTune_Bootstrap.csv');
predCsv = fullfile(outDir,'Manoj_vs_ClinicalFineTune_Predictions.csv');
outMat = fullfile(outDir,'Manoj_vs_ClinicalFineTune_Comparison.mat');
writetable(Metrics,metricsCsv);
writetable(BootstrapComparisons,bootstrapCsv);
writetable(Predictions,predCsv);
save(outMat,'Metrics','BootstrapComparisons','Predictions', ...
    'bootstrapDistributions','selectedThresholds','operatingPointNames', ...
    'hardModelFile','mixedModelFile','datasetFile','bootstrapSeed');

fprintf('\nSaved clinical fine-tuning comparison:\n%s\n%s\n%s\n%s\n', ...
    metricsCsv,bootstrapCsv,predCsv,outMat);
results = struct('Metrics',Metrics,'BootstrapComparisons',BootstrapComparisons, ...
    'metricsCsv',metricsCsv,'bootstrapCsv',bootstrapCsv,'predictionsCsv',predCsv,'comparisonMat',outMat);
end

%% Local functions
function assert_trained_checkpoint(S,modelFile)
% Fine-tuning epoch zero is valid ONLY with verified trained provenance.
if isfield(S,'bestEpoch') && isequal(S.bestEpoch,0) && ...
        isfield(S,'checkpointInfo') && ...
        isfield(S.checkpointInfo,'baselineIsTrained') && S.checkpointInfo.baselineIsTrained && ...
        isfield(S.checkpointInfo,'initialModelBestEpoch') && ...
        isfinite(S.checkpointInfo.initialModelBestEpoch) && S.checkpointInfo.initialModelBestEpoch>=1
    return;
end
if ~isfield(S,'bestEpoch') || ~isnumeric(S.bestEpoch) || ...
        ~isscalar(S.bestEpoch) || ~isfinite(S.bestEpoch) || ...
        S.bestEpoch<1 || S.bestEpoch~=floor(S.bestEpoch)
    error('Step12j:UntrainedCheckpoint', ...
        ['A trained checkpoint with bestEpoch >= 1 is required. ', ...
        'Epoch zero is random initialization and cannot be reported ', ...
        'as a trained CNN. Rerun the corrected trainer:\n%s'],modelFile);
end
end

function verify_model_evaluation_split(S,referenceFile)
assert(isfield(S,'opts') && isfield(S.opts,'reviewerDatasetFile'), ...
    'Model provenance is missing its reviewerDatasetFile.');
sourceFile = char(S.opts.reviewerDatasetFile);
assert(isfile(sourceFile),'Model dataset is missing: %s',sourceFile);
fields = {'y_val','y_test','subject_id_val','subject_id_test', ...
    'base_val','base_test'};
reference = load(referenceFile,fields{:});
source = load(sourceFile,fields{:});
for ii = 1:numel(fields)
    key = fields{ii};
    assert(isfield(reference,key) && isfield(source,key), ...
        'Required evaluation metadata is missing: %s',key);
    if strncmp(key,'y_',2)
        same = isequal(double(reference.(key)(:)),double(source.(key)(:)));
    else
        same = isequal(string(reference.(key)(:)),string(source.(key)(:)));
    end
    assert(same,'Model evaluation rows do not match reference %s: %s', ...
        key,sourceFile);
end
end

function [bestThreshold,bestBA] = select_threshold_by_ba(y,p,grid)
ba = nan(numel(grid),1);
for ii = 1:numel(grid)
    S = threshold_metrics(y,p,grid(ii));
    ba(ii) = S.BalancedAccuracy;
end
bestBA = max(ba);
candidates = find(abs(ba-bestBA)<1e-12);
% Prefer the highest threshold among exact ties.
bestThreshold = max(grid(candidates));
end

function threshold = select_threshold_for_sensitivity(y,p,grid,target)
sens = nan(numel(grid),1);
spec = nan(numel(grid),1);
for ii = 1:numel(grid)
    S = threshold_metrics(y,p,grid(ii));
    sens(ii) = S.Sensitivity;
    spec(ii) = S.Specificity;
end
eligible = find(sens>=target);
if isempty(eligible)
    [~,idx] = max(sens);
    threshold = grid(idx);
    warning('No threshold reached validation sensitivity %.2f.',target);
    return;
end
bestSpec = max(spec(eligible));
candidates = eligible(abs(spec(eligible)-bestSpec)<1e-12);
threshold = max(grid(candidates));
end

function S = threshold_metrics(y,p,threshold)
y = double(y(:));
pred = double(p(:)>=threshold);
S.TP = sum(pred==1 & y==1);
S.TN = sum(pred==0 & y==0);
S.FP = sum(pred==1 & y==0);
S.FN = sum(pred==0 & y==1);
S.Accuracy = safe_div(S.TP+S.TN,numel(y));
S.Sensitivity = safe_div(S.TP,S.TP+S.FN);
S.Specificity = safe_div(S.TN,S.TN+S.FP);
S.Precision = safe_div(S.TP,S.TP+S.FP);
S.F1 = safe_div(2*S.Precision*S.Sensitivity, ...
    S.Precision+S.Sensitivity);
S.BalancedAccuracy = mean([S.Sensitivity S.Specificity],'omitnan');
end

function S = subject_macro_metrics(y,p,subjects,threshold)
u = unique(subjects,'stable');
sens = nan(numel(u),1);
spec = nan(numel(u),1);
ba = nan(numel(u),1);
for ii = 1:numel(u)
    use = subjects==u(ii);
    one = threshold_metrics(y(use),p(use),threshold);
    sens(ii) = one.Sensitivity;
    spec(ii) = one.Specificity;
    ba(ii) = one.BalancedAccuracy;
end
S.Sensitivity = mean(sens,'omitnan');
S.Specificity = mean(spec,'omitnan');
S.BalancedAccuracy = mean(ba,'omitnan');
end

function [pointDifference,ci,boot] = paired_subject_bootstrap_ba( ...
    y,pA,thresholdA,pB,thresholdB,subjects,nBootstrap)
u = unique(subjects,'stable');
n = numel(u);
d = nan(n,1);
for ii = 1:n
    use = subjects==u(ii);
    a = threshold_metrics(y(use),pA(use),thresholdA);
    b = threshold_metrics(y(use),pB(use),thresholdB);
    d(ii) = b.BalancedAccuracy-a.BalancedAccuracy;
end
pointDifference = mean(d,'omitnan');
boot = nan(nBootstrap,1);
for bb = 1:nBootstrap
    sampled = randi(n,n,1);
    boot(bb) = mean(d(sampled),'omitnan');
end
ci = prctile(boot,[2.5 97.5]);
end

function auc = safe_auc_roc(y,p)
try
    [~,~,~,auc] = perfcurve(y,p,1);
catch
    pos = p(y==1);
    neg = p(y==0);
    comparisons = bsxfun(@minus,pos(:),neg(:)');
    auc = mean(comparisons(:)>0)+0.5*mean(comparisons(:)==0);
end
end

function ap = average_precision(y,p)
y = double(y(:));
p = double(p(:));
[~,order] = sort(p,'descend');
ys = y(order)==1;
tp = cumsum(ys);
fp = cumsum(~ys);
precision = tp./max(tp+fp,1);
recall = tp./max(sum(ys),1);
ap = sum((recall-[0; recall(1:end-1)]).*precision);
end

function value = safe_div(a,b)
if b==0
    value = NaN;
else
    value = a/b;
end
end
