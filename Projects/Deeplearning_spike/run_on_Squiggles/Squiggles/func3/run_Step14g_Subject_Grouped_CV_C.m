function R = run_Step14g_Subject_Grouped_CV_C(datasetFile, outDir, folds, trainingSet)
% Five-fold subject-grouped CV for the 1-70 Hz CNN with polarity augmentation.
% Run on Squiggles. Call with no inputs to preview the fold counts.
% Pass [], [], 1 to run fold 1, or [], [], 1:5 to run/resume all five.
% Use trainingSet='manoj_only' for the matched baseline. The default
% 'manoj_clinical' includes clinical spikes in each training fold.
% The original X_test is excluded. In each CV dataset, X_val is the inner
% validation fold and X_test is the outer held-out development fold.
if nargin < 1 || isempty(datasetFile)
    datasetFile = ['/data/MEG/Research/SpikeDetection/DL_model/' ...
        'dataset_ManojPlusClinical_bp1_70_notch59_61_20261103_155918.mat'];
end
if nargin < 4 || isempty(trainingSet), trainingSet = "manoj_clinical"; end
trainingSet = string(trainingSet);
assert(isscalar(trainingSet) && any(trainingSet==["manoj_clinical","manoj_only"]), ...
    'Choose manoj_clinical or manoj_only.');
includeClinical = trainingSet=="manoj_clinical";
if nargin < 2 || isempty(outDir)
    if includeClinical
        folderName = 'cv_ManojPlusClinical_bp1_70_polarity';
    else
        folderName = 'cv_ManojOnly_bp1_70_polarity';
    end
    outDir = fullfile(fileparts(datasetFile),folderName);
end
if nargin < 3, folds = []; end
K = 5;
assert(isnumeric(folds) && (isempty(folds) || isvector(folds)) && ...
    all(ismember(folds(:),1:K)), ...
    'Specify fold numbers from 1 to 5, or leave empty to preview.');
folds = unique(folds,'stable');
assert(isfile(datasetFile),'Dataset missing: %s',datasetFile);

metaFields = {'normalizationC','preprocessSpec','buildInfo','chanLabels', ...
    'Fs','FsModel','Cmodel','Tmodel','tsec','mu','sig'};
rowFields = {'y_train','y_val','base_train','base_val','event_uid_train', ...
    'event_uid_val','subject_id_train','subject_id_val','subject_id_test', ...
    'EventPlan','training_source'};
D = load(datasetFile,metaFields{:},rowFields{:});
assert(all(isfield(D,[metaFields rowFields])) && D.buildInfo.complete && ...
    strcmp(D.normalizationC.version,'run_type_robust_v1') && ...
    isequal(D.preprocessSpec.bpFreq,[1 70]) && ...
    strcmp(D.preprocessSpec.lineNoiseMethod,'notch'), ...
    'Use the completed 1-70 Hz Normalization C combined dataset.');
nTrain = numel(D.y_train);
nVal = numel(D.y_val);
labels = [double(D.y_train(:));double(D.y_val(:))];
subjects = [string(D.subject_id_train(:));string(D.subject_id_val(:))];
bases = [string(D.base_train(:));string(D.base_val(:))];
uid = [string(D.event_uid_train(:));string(D.event_uid_val(:))];
source = [string(D.training_source(:));repmat("manoj_reviewer",nVal,1)];
clinical = source=="clinical_report_positive";
assert(numel(D.training_source)==nTrain && all(ismember(labels,[0 1])) && ...
    all(ismember(source,["manoj_reviewer","clinical_report_positive"])) && ...
    any(clinical) && all(labels(clinical)==1), ...
    'Expected Manoj candidates and clinical positives, without sampled background.');
keys = subject_key(subjects);
assert(isempty(intersect(keys,subject_key(D.subject_id_test))) && ...
    isempty(intersect(keys(clinical),keys(~clinical))), ...
    'Original test, clinical, and Manoj development subjects must be disjoint.');
assert(all(~ismissing(uid) & strlength(uid)>0) && numel(unique(uid))==numel(uid), ...
    'Development epoch IDs must be present and unique.');
eventPlan = D.EventPlan(D.EventPlan.Keep,:);
[matched, eventRow] = ismember(uid(~clinical),string(eventPlan.EventUID));
assert(all(matched) && numel(unique(string(eventPlan.EventUID)))==height(eventPlan) && ...
    isequal(double(eventPlan.Label(eventRow)),labels(~clinical)) && ...
    isequal(subject_key(eventPlan.Subject(eventRow)),keys(~clinical)) && ...
    all(string(eventPlan.Source(eventRow(labels(~clinical)==0)))=="candidate_rejected"), ...
    'Development labels, subjects, and candidate IDs must match EventPlan.');

% Distribute blocks of subjects with similar marked-spike counts across folds.
[patients,~,patientIdx] = unique(keys(~clinical));
nSpikes = accumarray(patientIdx,labels(~clinical),[],@sum);
nUnmatched = accumarray(patientIdx,1-labels(~clinical),[],@sum);
assert(numel(patients)>=K,'Need at least five Manoj development subjects.');
[~, order] = sortrows([nSpikes nUnmatched],[-1 -2]);
stream = RandStream('mt19937ar','Seed',20261029);
patientFold = zeros(numel(patients),1);
for first = 1:K:numel(order)
    block = order(first:min(first+K-1,numel(order)));
    allocation = randperm(stream,K);
    patientFold(block) = allocation(1:numel(block));
end
outerFold = zeros(numel(labels),1);
outerFold(~clinical) = patientFold(patientIdx);

ledger = table([ones(nTrain,1);2*ones(nVal,1)],[(1:nTrain)';(1:nVal)'], ...
    labels,subjects,bases,uid,source,outerFold, ...
    'VariableNames',{'SourceArray','SourceRow','Label','Subject','Base', ...
    'EventUID','Source','OuterFold'});
R.TrainingSet = trainingSet;
R.SubjectFolds = table(patients,patientFold,nSpikes,nUnmatched);
R.Plan = table();
role = ["train","val","test"];
for f = 1:K
    rows = fold_rows(outerFold,f,K,includeClinical);
    for j = 1:numel(role)
        take = rows{j};
        assert(any(labels(take)==1) && any(labels(take)==0), ...
            'Fold %d %s needs both classes.',f,role(j));
        counts = table(f,role(j),numel(unique(keys(take))),nnz(take), ...
            nnz(labels(take)==1),nnz(labels(take)==0),nnz(clinical(take)), ...
            'VariableNames',{'Fold','Split','Subjects','Epochs','Spikes','Unmatched','ClinicalSpikes'});
        R.Plan = [R.Plan;counts];
    end
end
disp(R.Plan)
R.FoldMetrics = table();
R.Aggregate = table();
if isempty(folds), return; end

assert(exist('run_Step13o_NormalizationC','file')==2 && ...
    exist('Step14f_Compare_CNNs_On_Reviewer_CandidatesC','file')==2, ...
    'Add the Step13o trainer and Step14f scorer to the MATLAB path.');
trainer = which('Step12e_Train_Reviewer_Supervised_CNN_FromScratch');
assert(~isempty(trainer) && contains(fileread(trainer),'trained_epochs_only_v1'), ...
    'Load the updated Step12e trainer that selects trained checkpoints only.');
if ~isfolder(outDir), mkdir(outDir); end
baseMeta = rmfield(D,rowFields);
for f = folds(:).'
    folder = fullfile(outDir,sprintf('fold_%02d',f));
    if ~isfolder(folder), mkdir(folder); end
    foldFile = fullfile(folder,'dataset.mat');
    modelFile = fullfile(folder,'model.mat');
    resultFile = fullfile(folder,'results.mat');

    rows = fold_rows(outerFold,f,K,includeClinical);
    FoldRows = ledger;
    FoldRows.Split = repmat("excluded",height(ledger),1);
    FoldRows.SplitRow = zeros(height(ledger),1);
    for j = 1:numel(role)
        FoldRows.Split(rows{j}) = role(j);
        FoldRows.SplitRow(rows{j}) = (1:nnz(rows{j}))';
    end

    if ~isfile(foldFile)
        write_fold(datasetFile,foldFile,baseMeta,FoldRows,eventPlan,role,trainingSet);
    else
        saved = load(foldFile,'FoldRows','CVSourceDataset','buildInfo');
        assert(isfield(saved,'FoldRows') && isfield(saved,'CVSourceDataset') && ...
            isfield(saved,'buildInfo') && saved.buildInfo.complete && ...
            isequal(saved.FoldRows,FoldRows) && ...
            strcmp(saved.CVSourceDataset,datasetFile), ...
            'Existing fold dataset differs from the planned data: %s',foldFile);
    end

    if ~isfile(resultFile)
        if ~isfile(modelFile)
            trainOpts = struct('outModel',modelFile,'usePolarityAugmentation',true, ...
                'polarityFlipProbability',0.5);
            run_Step13o_NormalizationC(foldFile,trainOpts);
        end
        checkpoint = load(modelFile,'opts','bestEpoch');
        assert(checkpoint.bestEpoch>=1 && strcmp(checkpoint.opts.reviewerDatasetFile,foldFile) && ...
            checkpoint.opts.usePolarityAugmentation && checkpoint.opts.polarityFlipProbability==0.5, ...
            'Existing checkpoint does not match the planned fold training: %s',modelFile);
        [Summary,Scores] = Step14f_Compare_CNNs_On_Reviewer_CandidatesC( ...
            modelFile,foldFile,0.90);
        Summary.Fold = repmat(f,height(Summary),1);
        Scores.Fold = repmat(f,height(Scores),1);
        stage = [tempname(folder) '.mat'];
        save(stage,'Summary','Scores','-v7.3');
        [ok,message] = movefile(stage,resultFile);
        assert(ok,'Could not save fold results: %s',message);
    end

    saved = load(resultFile,'Summary');
    outer = saved.Summary(saved.Summary.Split=="test",:);
    assert(height(outer)==1 && outer.Fold==f,'Unexpected outer-fold results.');
    outer.Split(:) = "outer_test";
    R.FoldMetrics = [R.FoldMetrics;outer];
end
T = R.FoldMetrics;
apSpread = NaN;
if height(T)>1, apSpread = std(T.AP); end
tp = sum(T.SpikesCaught);
fp = sum(T.RejectedFlagged);
R.Aggregate = table(height(T),K,mean(T.AP),apSpread,tp,sum(T.Spikes),fp,sum(T.Rejected), ...
    100*tp/sum(T.Spikes),100*tp/(tp+fp), ...
    'VariableNames',{'FoldsScored','TotalFolds','MeanFoldAP','SDFoldAP','SpikesCaught', ...
    'Spikes','UnmatchedFlagged','Unmatched','PooledRecallPct','PooledPrecisionPct'});
disp(R.FoldMetrics)
disp(R.Aggregate)
end

function rows = fold_rows(outerFold,f,K,includeClinical)
inner = mod(f,K)+1;
train = outerFold~=f & outerFold~=inner & (includeClinical | outerFold>0);
rows = {train,outerFold==inner,outerFold==f};
end

function write_fold(datasetFile, foldFile, F, FoldRows, eventPlan, roles, trainingSet)
F.CVSourceDataset = char(datasetFile);
F.CVTrainingSet = char(trainingSet);
F.FoldRows = FoldRows;
F.training_source = FoldRows.Source(FoldRows.Split=="train");
if trainingSet=="manoj_only" && isfield(F.buildInfo,'clinicalAddition')
    F.buildInfo = rmfield(F.buildInfo,'clinicalAddition');
end
F.EventPlan = eventPlan([],:);
F.EventPlan.Split = strings(0,1);
F.buildInfo.complete = false;
F.Tsummary = table();
for role = roles
    j = find(FoldRows.Split==role);
    F.("y_"+role) = FoldRows.Label(j);
    F.("base_"+role) = cellstr(FoldRows.Base(j));
    F.("subject_id_"+role) = cellstr(FoldRows.Subject(j));
    F.("event_uid_"+role) = FoldRows.EventUID(j);
    j = j(FoldRows.Source(j)=="manoj_reviewer");
    [found, order] = ismember(FoldRows.EventUID(j),string(eventPlan.EventUID));
    assert(all(found),'Missing Manoj event provenance.');
    E = eventPlan(order,:);
    E.Split = repmat(role,height(E),1);
    E.SplitRow = FoldRows.SplitRow(j);
    F.EventPlan = [F.EventPlan;E];
end
stage = [tempname(fileparts(foldFile)) '.mat'];
removeStage = onCleanup(@() delete_stage(stage));
save(stage,'-struct','F','-v7.3');
src = matfile(datasetFile);
dst = matfile(stage,'Writable',true);
C = F.Cmodel;
T = F.Tmodel;
for role = roles
    dstName = ['X_' char(role)];
    dst.(dstName)(nnz(FoldRows.Split==role),C,T) = single(0);
end
sourceNames = ["X_train","X_val"];
for i = 1:numel(sourceNames)
    srcName = char(sourceNames(i));
    indices = find(FoldRows.SourceArray==i);
    n = numel(indices);
    assert(isequal(size(src,srcName),[n C T]),'Source tensor and metadata disagree.');
    for first = 1:128:n
        part = first:min(first+127,n);
        info = FoldRows(indices(part),:);
        if all(info.Split=="excluded"), continue; end
        block = src.(srcName)(part,1:C,1:T);
        for role = roles
            pick = info.Split==role;
            if any(pick)
                dstName = ['X_' char(role)];
                dst.(dstName)(info.SplitRow(pick),1:C,1:T) = block(pick,:,:);
            end
        end
    end
end
clear dst
buildInfo = F.buildInfo;
buildInfo.complete = true;
save(stage,'buildInfo','-append');
assert(~isfile(foldFile),'The fold dataset already exists.');
[ok,message] = movefile(stage,foldFile);
assert(ok,'Could not finalize fold dataset: %s',message);
end

function delete_stage(path)
if isfile(path), delete(path); end
end

function key = subject_key(x)
key = regexprep(lower(strtrim(string(x(:)))),'_run_?\d+.*$','');
key = regexprep(key,'[^a-z0-9]','');
assert(all(~ismissing(key) & strlength(key)>0),'Missing subject ID.');
end