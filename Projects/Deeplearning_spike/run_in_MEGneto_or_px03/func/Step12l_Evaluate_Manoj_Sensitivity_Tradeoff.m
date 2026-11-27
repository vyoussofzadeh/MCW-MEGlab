function R = Step12l_Evaluate_Manoj_Sensitivity_Tradeoff(optsIn)
% Compare operating points using saved selected-checkpoint probabilities.
% Choose thresholds from validation only. No network inference or retraining.
% Run on Squiggles: R = Step12l_Evaluate_Manoj_Sensitivity_Tradeoff;
if nargin<1 || isempty(optsIn), optsIn=struct(); end
dlRoot='/data/MEG/Research/SpikeDetection/DL_model';
outputRoot='/data/MEG/Research/SpikeDetection/DL_modeloutput';
opts.datasetFile=fullfile(dlRoot, ...
    'dataset_DL_ready_candidateRejected_ManojOnly_win_m250_p500_bp5_50.mat');
opts.modelFile=fullfile(outputRoot,'model_outputs_gt75_bp5_50_m250_p500', ...
    'Step12e_model_reviewer_hardnegative_ManojOnly_fromscratch.mat');
opts.outRoot=fullfile(outputRoot,'reviewer_supervised_training','manoj_sensitivity_tradeoff');
fields=fieldnames(optsIn);
for ii=1:numel(fields), opts.(fields{ii})=optsIn.(fields{ii}); end
assert(isfile(opts.datasetFile),'Dataset not found:\n%s',opts.datasetFile);
assert(isfile(opts.modelFile),'Model not found:\n%s',opts.modelFile);
H=load(opts.datasetFile,'y_val','y_test','subject_id_val','subject_id_test');
S=load(opts.modelFile,'pVal','pTest','bestEpoch','yPredVal','yPredTest','valAcc','testAcc');
assert(all(isfield(H,{'y_val','y_test','subject_id_val','subject_id_test'})), ...
    'Dataset lacks evaluation labels or patient identifiers.');
assert(all(isfield(S,{'pVal','pTest','bestEpoch','yPredVal','yPredTest','valAcc','testAcc'})), ...
    'Model lacks saved selected-checkpoint scores and audit fields.');
assert(isscalar(S.bestEpoch) && S.bestEpoch>=1,'A trained checkpoint is required.');
yVal=double(H.y_val(:)); yTest=double(H.y_test(:));
pVal=double(S.pVal(:)); pTest=double(S.pTest(:));
assert(numel(pVal)==numel(yVal) && numel(pTest)==numel(yTest), ...
    'Scores/labels have different lengths; use the dataset used for this model.');
assert(all(ismember([yVal;yTest],[0 1])) && numel(unique(yVal))==2 && ...
    numel(unique(yTest))==2,'Both evaluation splits need binary spike/no-spike labels.');
assert(all(isfinite([pVal;pTest])) && all([pVal;pTest]>=0) && all([pVal;pTest]<=1), ...
    'Saved spike scores must be finite probabilities between zero and one.');
assert(numel(S.yPredVal)==numel(yVal) && numel(S.yPredTest)==numel(yTest) && ...
    abs(mean(double(S.yPredVal(:))==yVal)-double(S.valAcc))<1e-10 && ...
    abs(mean(double(S.yPredTest(:))==yTest)-double(S.testAcc))<1e-10, ...
    'Dataset labels do not reproduce the saved checkpoint accuracy; check dataset versions.');
assert(numel(H.subject_id_val)==numel(yVal) && numel(H.subject_id_test)==numel(yTest), ...
    'Patient identifiers do not match the evaluation rows.');
assert(isempty(intersect(string(H.subject_id_val),string(H.subject_id_test))), ...
    'Validation and test patients overlap.');

% This grid matches Step12f's existing maximum-validation-BA comparison.
% Complete all threshold selection BEFORE using any test outcomes.
grid=(0:0.005:1)';
valSensitivity=zeros(size(grid)); valBA=zeros(size(grid));
for ii=1:numel(grid)
    m=metrics(yVal,pVal,grid(ii));
    valSensitivity(ii)=m.Sensitivity; valBA(ii)=m.BalancedAccuracy;
end
[~,best]=max(valBA);
thresholds=[0.5; grid(best); NaN; NaN];
targets=[0.80;0.90];
for ii=1:numel(targets)
    eligible=find(valSensitivity>=targets(ii));
    assert(~isempty(eligible),'No validation threshold reaches the sensitivity target.');
    % Largest eligible cutoff also maximizes specificity on this grid.
    thresholds(ii+2)=grid(eligible(end));
end
rules={'Default threshold';'Maximum validation BA'; ...
    'Validation sensitivity >= 80%';'Validation sensitivity >= 90%'};

Metrics=table();
for ii=1:numel(thresholds)
    v=metrics(yVal,pVal,thresholds(ii));
    t=metrics(yTest,pTest,thresholds(ii));
    macroBA=subject_macro_ba(yTest,pTest,H.subject_id_test,thresholds(ii));
    row=table(string(rules{ii}),thresholds(ii),v.Sensitivity,v.Specificity, ...
        v.BalancedAccuracy,t.Accuracy,t.Sensitivity,t.Specificity,t.Precision, ...
        t.F1,t.BalancedAccuracy,macroBA,t.TP,t.FP,t.TN,t.FN, ...
        'VariableNames',{'OperatingPoint','Threshold','ValidationSensitivity', ...
        'ValidationSpecificity','ValidationBalancedAccuracy','TestAccuracy', ...
        'TestSensitivity','TestSpecificity','TestPrecision','TestF1', ...
        'TestBalancedAccuracy','TestSubjectMacroBA','TP','FP','TN','FN'});
    if isempty(Metrics), Metrics=row; else, Metrics=[Metrics;row]; end %#ok<AGROW>
end
fprintf('\nSelected checkpoint: epoch %d\n',S.bestEpoch);
fprintf('Validation: %d spikes / %d candidates; test: %d spikes / %d candidates.\n', ...
    sum(yVal==1),numel(yVal),sum(yTest==1),numel(yTest));
disp(Metrics(:,{'OperatingPoint','Threshold','ValidationSensitivity', ...
    'TestSensitivity','TestSpecificity','TestPrecision','TestBalancedAccuracy','FP','FN'}));
fprintf(['Rates are proportions. Sensitivity targets apply to VALIDATION only; ', ...
    'test sensitivity can differ.\n']);
fprintf(['Changing a threshold does not change AUROC or average precision. ', ...
    'False positives here are sampled-candidate counts, not false positives/hour.\n']);

outDir=fullfile(opts.outRoot,['run_' datestr(now,'yyyymmdd_HHMMSS')]);
assert(~isfolder(outDir),'Result folder already exists; rerun after a second.');
[ok,msg]=mkdir(outDir); assert(ok,'Cannot create output folder: %s',msg);
R=struct('Metrics',Metrics,'modelFile',opts.modelFile,'datasetFile',opts.datasetFile, ...
    'bestEpoch',S.bestEpoch,'thresholdSelection','validation-only, fixed 0.005 grid', ...
    'outDir',outDir);
save(fullfile(outDir,'Manoj_Sensitivity_Tradeoff.mat'),'R');
try
    writetable(Metrics,fullfile(outDir,'Manoj_Sensitivity_Tradeoff.csv'));
catch ME
    warning('CSV export failed; the results are saved in the MAT file:\n%s',ME.message);
end
fprintf('Sensitivity comparison saved:\n%s\n',outDir);
end

function M=metrics(y,p,threshold)
pred=p>=threshold;
M.TP=sum(pred & y==1); M.FP=sum(pred & y==0);
M.TN=sum(~pred & y==0); M.FN=sum(~pred & y==1);
M.Sensitivity=M.TP/(M.TP+M.FN);
M.Specificity=M.TN/(M.TN+M.FP);
M.Precision=NaN;
if M.TP+M.FP>0, M.Precision=M.TP/(M.TP+M.FP); end
M.F1=2*M.TP/(2*M.TP+M.FP+M.FN);
M.BalancedAccuracy=(M.Sensitivity+M.Specificity)/2;
M.Accuracy=(M.TP+M.TN)/numel(y);
end

function value=subject_macro_ba(y,p,subjects,threshold)
subjects=string(subjects(:)); ids=unique(subjects); values=nan(numel(ids),1);
for ii=1:numel(ids)
    use=subjects==ids(ii);
    if numel(unique(y(use)))==2
        m=metrics(y(use),p(use),threshold); values(ii)=m.BalancedAccuracy;
    end
end
values=values(isfinite(values));
if isempty(values), value=NaN; else, value=mean(values); end
end
