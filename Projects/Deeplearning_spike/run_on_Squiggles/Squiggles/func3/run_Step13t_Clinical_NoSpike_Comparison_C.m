function R = run_Step13t_Clinical_NoSpike_Comparison_C(baseModel, cappedDataset, opts)
% Score the original Step13o baseline or train and score its capped-MR3 pair.
% With only baseModel, rescore the original validation and test windows.
% Supply cappedDataset to train from scratch with the baseline's settings.
% Optional opts.outModel, opts.architectureModelFile, opts.recallTarget (.90).
if nargin<2, cappedDataset=''; end
if nargin<3, opts=struct(); end
o=struct('outModel','','architectureModelFile','','recallTarget',0.90);
assert(isstruct(opts)&&isscalar(opts),'Supply one options struct.');
for field=fieldnames(opts).'
    assert(isfield(o,field{1}),'Unknown option: %s',field{1});
    o.(field{1})=opts.(field{1});
end
validateattributes(o.recallTarget,{'numeric'},{'scalar','real','finite','>',0,'<=',1});
assert(exist('Step14f_Compare_CNNs_On_Reviewer_CandidatesC','file')==2, ...
    'Add the Step14f candidate comparison to the MATLAB path.');
baseModel=existing_file(baseModel);
M=load(baseModel,'opts','bestEpoch','spikeScoutMeta');
assert(all(isfield(M,{'opts','bestEpoch','spikeScoutMeta'}))&& ...
    isscalar(M.bestEpoch)&&isfinite(M.bestEpoch)&&M.bestEpoch>=1&& ...
    isfield(M.opts,'reviewerDatasetFile'), ...
    'Use the original Step13o checkpoint trained with held-out validation and test splits.');
baseData=existing_file(M.opts.reviewerDatasetFile);
splitFields={'y_train','event_uid_train','subject_id_train', ...
    'y_val','event_uid_val','subject_id_val','y_test','event_uid_test','subject_id_test'};
original=load(baseData,splitFields{:},'buildInfo');
assert(all(isfield(original,splitFields))&&isfield(original,'buildInfo')&& ...
    original.buildInfo.complete&&isfield(original.buildInfo,'clinicalAddition')&& ...
    ~isfield(original.buildInfo,'backgroundAddition')&& ...
    ~isfield(original.buildInfo,'clinicalNoSpikeAddition')&& ...
    ~isempty(original.y_val)&&~isempty(original.y_test), ...
    'The baseline must use the original Manoj + Clinical dataset with held-out splits.');
keys={'architectureModelFile','numEpochs','miniBatchSize','learnRate','rngSeed', ...
    'earlyStoppingPatience','usePolarityAugmentation','polarityFlipProbability'};
assert(all(isfield(M.opts,keys)),'The baseline checkpoint is missing Step13o training settings.');
training=keep_fields(M.opts,keys);
R=struct('BaselineModelFile',baseModel,'BenchmarkDatasetFile',baseData, ...
    'BaselineTrainingOptions',training,'RecallTarget',o.recallTarget);
if strlength(string(cappedDataset))==0
    [R.Summary,R.Scores]=Step14f_Compare_CNNs_On_Reviewer_CandidatesC(baseModel,baseData,o.recallTarget);
    return;
end

cappedDataset=existing_file(cappedDataset);
D=load(cappedDataset,splitFields{:},'buildInfo','training_source');
assert(all(isfield(D,splitFields))&&isfield(D,'buildInfo')&&D.buildInfo.complete&& ...
    isfield(D.buildInfo,'clinicalNoSpikeSelection')&&isfield(D,'training_source'), ...
    'Supply the completed capped clinical-negative MAT written by Step13s.');
for field=splitFields(4:end)
    name=field{1};
    assert(isequaln(D.(name),original.(name)), ...
        'The held-out rows differ in %s.',name);
end
nOriginal=numel(original.y_train);
nNew=numel(D.y_train)-nOriginal;
assert(nNew>0&&numel(D.training_source)==numel(D.y_train), ...
    'The capped dataset has no valid appended training rows.');
for field=splitFields(1:3)
    name=field{1};
    updated=D.(name)(:);
    prior=original.(name)(:);
    assert(isequaln(updated(1:nOriginal),prior), ...
        'The original training rows differ in %s.',name);
end
assert(all(D.y_train(nOriginal+1:end)==0)&& ...
    all(string(D.training_source(nOriginal+1:end))=="clinical_mr3_reference_unmatched"), ...
    'Expected only appended clinical MR3 reference negatives.');
assert(M.opts.balanceReviewerTrainClasses && ~M.opts.useReplay && ...
    M.opts.reviewerSpikeWeight==1 && M.opts.reviewerNoSpikeWeight==1 && ...
    strcmpi(M.opts.bestMetric,'valloss') && ~M.opts.evaluateTestDuringTraining && ...
    ~M.opts.applySoftmaxToOutput, ...
    'The baseline settings do not match the Step13o training recipe.');

if strlength(string(o.architectureModelFile))>0
    training.architectureModelFile=char(o.architectureModelFile);
end
training.architectureModelFile=existing_file(training.architectureModelFile);
if strlength(string(o.outModel))==0
    [folder,stem]=fileparts(cappedDataset);
    o.outModel=fullfile(folder,[stem '_SpikeScout_C.mat']);
end
training.outModel=char(o.outModel);
if isfile(training.outModel)
    candidate=load(training.outModel,'opts','bestEpoch','spikeScoutMeta');
    assert(all(isfield(candidate,{'opts','bestEpoch','spikeScoutMeta'}))&&candidate.bestEpoch>=1&& ...
        strcmp(candidate.opts.reviewerDatasetFile,cappedDataset)&& ...
        isequaln(keep_fields(candidate.opts,keys),keep_fields(training,keys)), ...
        'The model output is already used by a different training run. Supply a fresh opts.outModel.');
    fprintf('Reusing completed capped-MR3 model: %s\n',training.outModel);
else
    assert(exist('run_Step13o_NormalizationC','file')==2, ...
        'Add run_Step13o_NormalizationC and its Step12e trainer to the MATLAB path.');
    run_Step13o_NormalizationC(cappedDataset,training);
end

R.CappedDatasetFile=cappedDataset;
R.CappedModelFile=training.outModel;
R.CappedTrainingOptions=training;
R.AddedClinicalNegatives=nNew;
R.TrainingCounts=table(["Original";"Capped MR3"], ...
    [nnz(original.y_train==1);nnz(D.y_train==1)], ...
    [nnz(original.y_train==0);nnz(D.y_train==0)], ...
    'VariableNames',{'Dataset','Spikes','NoSpikes'});
R.TrainingCounts.BalancedDrawsPerEpoch=2*max(R.TrainingCounts.Spikes,R.TrainingCounts.NoSpikes);
disp(R.TrainingCounts);
[R.Summary,R.Scores]=Step14f_Compare_CNNs_On_Reviewer_CandidatesC( ...
    [string(baseModel);string(training.outModel)],baseData,o.recallTarget);
end

function result=keep_fields(options,fields)
result=struct();
for k=1:numel(fields)
    f=fields{k};
    assert(isfield(options,f),'Missing checkpoint training setting: %s',f);
    result.(f)=options.(f);
end
end

function path=existing_file(value)
path=char(value);
assert(isfile(path),'File unavailable on this MATLAB host: %s',path);
[ok,info]=fileattrib(path);
assert(ok&&isscalar(info),'Could not resolve file: %s',path);
path=info.Name;
end
