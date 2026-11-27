function R = Step12m_Create_Manoj_ROC_Figure(optsIn)
% Test-only ROC for the selected Manoj CNN; threshold points selected on VAL.
% Reads saved scores only. No retraining or MEG waveform loading.
% Squiggles: R = Step12m_Create_Manoj_ROC_Figure;
if nargin<1 || isempty(optsIn), optsIn=struct(); end
dlRoot='/data/MEG/Research/SpikeDetection/DL_model';
modelRoot='/data/MEG/Research/SpikeDetection/DL_modeloutput';
datasetName='dataset_DL_ready_candidateRejected_ManojOnly_win_m250_p500_bp5_50.mat';
if ~ispc && isfile(fullfile(dlRoot,datasetName))
    opts.datasetFile=fullfile(dlRoot,datasetName);
    opts.modelFile=fullfile(modelRoot,'model_outputs_gt75_bp5_50_m250_p500', ...
        'Step12e_model_reviewer_hardnegative_ManojOnly_fromscratch.mat');
    opts.outRoot=fullfile(modelRoot,'reviewer_supervised_training','manoj_roc');
else
    if ispc, megRoot='Z:\'; else, megRoot='/MEG_data'; end
    opts.datasetFile=fullfile(megRoot,'AHW_SpikeAnalysis','Processed', ...
        'Spike-NoSpike_Mat_files_candidateRejected',datasetName);
    opts.modelFile=fullfile(megRoot,'MEG_Tools','SpikeScout','model', ...
        'model_candidateRejected_ManojOnly_win_m250_p500_bp5_50_103026_channelOrdered.mat');
    opts.outRoot=fullfile(megRoot,'AHW_SpikeAnalysis','Processed','Manoj_ROC');
end
fields=fieldnames(optsIn);
for ii=1:numel(fields), opts.(fields{ii})=optsIn.(fields{ii}); end
assert(isfile(opts.datasetFile),'Dataset not found:\n%s',opts.datasetFile);
assert(isfile(opts.modelFile),'Model not found:\n%s',opts.modelFile);
H=load(opts.datasetFile,'y_val','y_test','subject_id_val','subject_id_test');
S=load(opts.modelFile,'pVal','pTest','bestEpoch','yPredVal','yPredTest','valAcc','testAcc');
assert(all(isfield(S,{'pVal','pTest','bestEpoch','yPredVal','yPredTest','valAcc','testAcc'})), ...
    'Model lacks saved scores/audit fields for the selected checkpoint.');
assert(all(isfield(H,{'y_val','y_test','subject_id_val','subject_id_test'})), ...
    'Dataset lacks evaluation labels or patient IDs.');
yVal=double(H.y_val(:)); yTest=double(H.y_test(:));
pVal=double(S.pVal(:)); pTest=double(S.pTest(:));
assert(S.bestEpoch>=1 && numel(pVal)==numel(yVal) && numel(pTest)==numel(yTest), ...
    'Selected model and dataset dimensions do not match.');
assert(numel(unique(yVal))==2 && numel(unique(yTest))==2 && ...
    all(ismember([yVal;yTest],[0 1])),'Both splits require binary labels.');
assert(all(isfinite([pVal;pTest])) && all([pVal;pTest]>=0) && all([pVal;pTest]<=1), ...
    'Saved scores are not valid probabilities.');
assert(numel(S.yPredVal)==numel(yVal) && numel(S.yPredTest)==numel(yTest) && ...
    abs(mean(double(S.yPredVal(:))==yVal)-double(S.valAcc))<1e-10 && ...
    abs(mean(double(S.yPredTest(:))==yTest)-double(S.testAcc))<1e-10, ...
    'Dataset labels do not reproduce saved model accuracy; check versions.');
assert(numel(H.subject_id_val)==numel(yVal) && numel(H.subject_id_test)==numel(yTest) && ...
    isempty(intersect(string(H.subject_id_val),string(H.subject_id_test))), ...
    'Evaluation patient metadata are invalid or overlap.');

% Threshold rules applied to validation scores, without using test outcomes.
thresholdGrid=(0:0.005:1)'; valSens=zeros(size(thresholdGrid)); valBA=zeros(size(thresholdGrid));
for ii=1:numel(thresholdGrid)
    [sens,spec]=rates(yVal,pVal,thresholdGrid(ii));
    valSens(ii)=sens; valBA(ii)=(sens+spec)/2;
end
[~,best]=max(valBA);
cutoffs=[0.5; thresholdGrid(best); NaN; NaN];
targets=[0.80;0.90];
for ii=1:numel(targets)
    eligible=find(valSens>=targets(ii));
    assert(~isempty(eligible),'A validation sensitivity target could not be reached.');
    cutoffs(ii+2)=thresholdGrid(eligible(end));
end
rules={'Default';'Maximum validation BA';'80% validation sensitivity';'90% validation sensitivity'};

[fpr,tpr,rocCutoffs,auroc]=roc_curve(yTest,pTest);
testSens=zeros(4,1); testSpec=zeros(4,1); fp=zeros(4,1); fn=zeros(4,1);
for ii=1:4
    [testSens(ii),testSpec(ii),fp(ii),fn(ii)]=rates(yTest,pTest,cutoffs(ii));
end
OperatingPoints=table(string(rules),cutoffs,testSens,testSpec, ...
    (testSens+testSpec)/2,fp,fn,'VariableNames', ...
    {'Rule','Threshold','TestSensitivity','TestSpecificity','TestBalancedAccuracy','FP','FN'});
nSubjects=numel(unique(string(H.subject_id_test)));

fig=figure('Color','w','Units','inches','Position',[1 1 8 7], ...
    'Name','Manoj CNN - test ROC','NumberTitle','off');
ax=axes('Parent',fig,'Position',[0.13 0.16 0.81 0.69]); hold(ax,'on');
hChance=plot(ax,[0 1],[0 1],'--','Color',[0.65 0.65 0.65],'LineWidth',1.1);
hRoc=plot(ax,fpr,tpr,'Color',[0.04 0.32 0.53],'LineWidth',2.4);
colors=[0.28 0.52 0.70;0.29 0.33 0.38;0.88 0.43 0.09;0.13 0.53 0.40];
markers={'o','s','o','^'}; handles=gobjects(4,1);
for ii=1:4
    handles(ii)=plot(ax,1-testSpec(ii),testSens(ii),markers{ii}, ...
        'MarkerSize',8+2*(ii==3),'MarkerFaceColor',colors(ii,:), ...
        'MarkerEdgeColor','w','LineWidth',1.0);
end
xlim(ax,[0 1]); ylim(ax,[0 1]); axis(ax,'square');
set(ax,'FontName','Arial','FontSize',11,'XTick',0:0.2:1,'YTick',0:0.2:1, ...
    'Box','off','LineWidth',1,'TickDir','out','GridAlpha',0.12);
grid(ax,'on');
xlabel(ax,'False-positive rate (1 - specificity)','FontSize',12);
ylabel(ax,'True-positive rate (sensitivity)','FontSize',12);
legendLabels={sprintf('Test ROC | AUROC %.3f',auroc), ...
    sprintf('Default: t = %.3f',cutoffs(1)), ...
    sprintf('Maximum validation BA: t = %.3f',cutoffs(2)), ...
    sprintf('80%% validation sensitivity: t = %.3f',cutoffs(3)), ...
    sprintf('90%% validation sensitivity: t = %.3f',cutoffs(4)), ...
    'Chance reference'};
legend(ax,[hRoc;handles;hChance],legendLabels,'Location','southeast', ...
    'FontSize',9,'Box','off','Interpreter','none');
annotation(fig,'textbox',[0.09 0.91 0.86 0.07],'String','Manoj-trained CNN: test ROC', ...
    'FontName','Arial','FontSize',16,'FontWeight','bold','EdgeColor','none', ...
    'HorizontalAlignment','center');
annotation(fig,'textbox',[0.08 0.865 0.88 0.05], ...
    'String',sprintf('%d test patients | %d candidate epochs (%d spikes / %d rejected)', ...
    nSubjects,numel(yTest),sum(yTest==1),sum(yTest==0)), ...
    'FontName','Arial','FontSize',10,'EdgeColor','none','HorizontalAlignment','center');
annotation(fig,'textbox',[0.07 0.025 0.89 0.065], ...
    'String',{sprintf('Epoch %d. Default cutoff fixed; other cutoffs selected on validation data.',S.bestEpoch), ...
    'Candidate-level internal evaluation; continuous-recording false positives/hour were not estimated.'}, ...
    'FontName','Arial','FontSize',8.5,'EdgeColor','none','HorizontalAlignment','center');

outDir=fullfile(opts.outRoot,['run_' datestr(now,'yyyymmdd_HHMMSS')]);
assert(~isfolder(outDir),'Output folder exists; rerun after a second.');
[ok,msg]=mkdir(outDir); assert(ok,'Cannot create output folder: %s',msg);
stem=fullfile(outDir,'SpikeScout_Manoj44_Test_ROC');
set(fig,'PaperUnits','inches','PaperSize',[8 7],'PaperPosition',[0 0 8 7]);
print(fig,[stem '.png'],'-dpng','-r300');
print(fig,[stem '.pdf'],'-dpdf','-painters');
savefig(fig,[stem '.fig']);
writetable(OperatingPoints,[stem '_OperatingPoints.csv']);
R=struct('AUROC',auroc,'OperatingPoints',OperatingPoints,'FPR',fpr,'TPR',tpr, ...
    'ROCCutoffs',rocCutoffs,'bestEpoch',S.bestEpoch,'nTestPatients',nSubjects, ...
    'nTestEpochs',numel(yTest),'modelFile',opts.modelFile,'datasetFile',opts.datasetFile, ...
    'outDir',outDir,'pngFile',[stem '.png'],'pdfFile',[stem '.pdf'],'figFile',[stem '.fig']);
save([stem '.mat'],'R');
fprintf('\nTest AUROC: %.5f | selected epoch %d\n',auroc,S.bestEpoch);
disp(OperatingPoints);
fprintf('ROC figure saved:\n%s\n%s\n',R.pngFile,R.pdfFile);
end

function [fpr,tpr,thresholds,auc]=roc_curve(y,p)
[scores,order]=sort(p(:),'descend'); positive=y(order)==1;
tp=cumsum(positive); fp=cumsum(~positive);
last=find([diff(scores)~=0; true]); % end of each equal-score group
tpr=[0;tp(last)/sum(y==1)]; fpr=[0;fp(last)/sum(y==0)];
thresholds=[Inf;scores(last)]; auc=trapz(fpr,tpr);
end

function [sensitivity,specificity,fp,fn]=rates(y,p,threshold)
pred=p>=threshold;
tp=sum(pred & y==1); fp=sum(pred & y==0);
tn=sum(~pred & y==0); fn=sum(~pred & y==1);
sensitivity=tp/(tp+fn); specificity=tn/(tn+fp);
end
