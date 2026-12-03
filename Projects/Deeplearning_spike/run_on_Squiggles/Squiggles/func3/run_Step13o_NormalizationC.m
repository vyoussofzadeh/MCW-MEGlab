function results = run_Step13o_NormalizationC(datasetFile, in)
% Train the EXISTING temporal CNN from scratch on experiment C inputs.
% Requires Step12e_Train_Reviewer_Supervised_CNN_FromScratch on the path.
% Writes a NEW model bundle for SpikeScout_Predict_Run_C, not the legacy GUI.
if nargin<2, in=struct(); end
o=struct('architectureModelFile', ...
    '/data/MEG/Research/SpikeDetection/DL_model/Step5_lowmem_CNN1D_bp5_50_m250_p500_20260604_134703.mat', ...
    'outModel','','numEpochs',40,'miniBatchSize',32,'learnRate',1e-4, ...
    'rngSeed',20261029,'earlyStoppingPatience',6, ...
    'usePolarityAugmentation',false,'polarityFlipProbability',0.5);
f=fieldnames(in);
for k=1:numel(f)
    assert(isfield(o,f{k}),'NormalizationC:Options','Unknown training option: %s',f{k});
    o.(f{k})=in.(f{k});
end
assert(isfile(datasetFile),'NormalizationC:Dataset','Dataset not found.');
D=load(datasetFile,'normalizationC','preprocessSpec','buildInfo', ...
    'chanLabels','FsModel','Cmodel','Tmodel','subject_id_train','subject_id_val','subject_id_test');
assert(isfield(D,'normalizationC') && strcmp(D.normalizationC.version,'run_type_robust_v1') && ...
    D.buildInfo.complete,'NormalizationC:Dataset','Expected a complete experiment C dataset.');
groups={D.subject_id_train,D.subject_id_val,D.subject_id_test};
for a=1:3
    groups{a}=unique(regexprep(lower(strtrim(string(groups{a}(:)))),'_run_?\d+.*$',''));
end
assert(isempty(intersect(groups{1},groups{2})) && isempty(intersect(groups{1},groups{3})) && ...
    isempty(intersect(groups{2},groups{3})),'NormalizationC:Leakage','Patient splits overlap.');
if isempty(o.outModel)
    versionTag='';
    if isfield(D.preprocessSpec,'lineNoiseMethod') && strcmp(D.preprocessSpec.lineNoiseMethod,'notch')
        versionTag='_notch59_61';
    end
    o.outModel=fullfile(fileparts(datasetFile),'model_outputs_normalizationC', ...
        ['Step13o_Manoj_RunTypeRobust_bp1_70' versionTag '_' datestr(now,'yyyymmdd_HHMMSS') '.mat']);
end
assert(~isfile(o.outModel),'NormalizationC:Exists','Choose a new outModel.');
assert(exist('Step12e_Train_Reviewer_Supervised_CNN_FromScratch','file')==2, ...
    'NormalizationC:Trainer','Add the parent SpikeScout code folder to the path.');
assert(isfile(o.architectureModelFile),'NormalizationC:Template','Architecture template not found.');
o.reviewerDatasetFile=char(datasetFile); o.originalDatasetFile='';
o.useReplay=false;
o.balanceReviewerTrainClasses=true; o.reviewerSpikeWeight=1; o.reviewerNoSpikeWeight=1;
o.bestMetric='valloss'; o.maxAllowedValAccDrop=Inf;
o.evaluateTestDuringTraining=false; o.applySoftmaxToOutput=false;
o.loadReviewerTrainToMemory=true; o.normalizationCVersion='run_type_robust_v1';
results=Step12e_Train_Reviewer_Supervised_CNN_FromScratch(o);
normalizationC=D.normalizationC;
spikeScoutMeta=struct('normalization',normalizationC, ...
    'preprocessSpec',D.preprocessSpec,'chanLabels',{D.chanLabels}, ...
    'FsModel',D.FsModel,'Cmodel',D.Cmodel,'Tmodel',D.Tmodel, ...
    'windowSec',D.buildInfo.windowSec,'classOrder',[0 1], ...
    'sourceDatasetFile',char(datasetFile),'requiredPredictor','SpikeScout_Predict_Run_C');
save(o.outModel,'spikeScoutMeta','normalizationC','-append');
fprintf('Experiment C bundle: %s\n',o.outModel);
fprintf('Inference: SpikeScout_Predict_Run_C(modelFile,rawFile,onsetSeconds)\n');
end
