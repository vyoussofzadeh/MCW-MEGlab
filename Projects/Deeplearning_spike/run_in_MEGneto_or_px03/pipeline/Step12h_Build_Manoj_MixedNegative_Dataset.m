%% Step12h_Build_Manoj_MixedNegative_Dataset.m
% Build a reviewer training dataset containing two kinds of negative epochs:
%   1) Manoj-rejected detector candidates (hard negatives)
%   2) Random background epochs from Manoj TRAIN subjects only
%
% Validation and test are copied unchanged from the Manoj hard-negative
% dataset. Random-background epochs from Manoj validation/test subjects are
% never added to training.

clc;
clear;

%% Settings
hardDatasetFile = ['/data/MEG/Research/SpikeDetection/DL_model/', ...
    'dataset_DL_ready_candidateRejected_ManojOnly_', ...
    'win_m250_p500_bp5_50.mat'];
randomDatasetFile = ['/data/MEG/Research/SpikeDetection/DL_model/', ...
    'dataset_DL_ready_reviewer_supervised_win_m250_p500_bp5_50.mat'];
outFile = ['/data/MEG/Research/SpikeDetection/DL_model/', ...
    'dataset_DL_ready_candidateRejected_ManojMixedNegatives_', ...
    'win_m250_p500_bp5_50.mat'];

% Random background will make up this fraction of all training negatives.
% The remaining negatives are Manoj-rejected detector candidates.
randomBackgroundFraction = 0.30;
rngSeed = 20261027;
batchSize = 128;

assert(randomBackgroundFraction>=0 && randomBackgroundFraction<1, ...
    'randomBackgroundFraction must be in [0,1).');
assert(isfile(hardDatasetFile), 'Missing Manoj dataset: %s', hardDatasetFile);
assert(isfile(randomDatasetFile), ...
    'Missing random-background reviewer dataset: %s', randomDatasetFile);

%% Metadata
hardVars = {'y_train','y_val','y_test', ...
    'subject_id_train','subject_id_val','subject_id_test', ...
    'base_train','base_val','base_test','trainSubj','valSubj','testSubj', ...
    'mu','sig','Fs'};
H = load(hardDatasetFile, hardVars{:});

requiredHard = {'y_train','y_val','y_test','subject_id_train', ...
    'subject_id_val','subject_id_test','base_train','base_val','base_test', ...
    'mu','sig'};
for ii = 1:numel(requiredHard)
    assert(isfield(H,requiredHard{ii}), ...
        'Hard-negative dataset is missing %s.', requiredHard{ii});
end

randomVars = {'y_train','y_val','y_test', ...
    'subject_id_train','subject_id_val','subject_id_test', ...
    'base_train','base_val','base_test','mu','sig'};
R = load(randomDatasetFile, randomVars{:});
requiredRandom = {'y_train','y_val','y_test','subject_id_train', ...
    'subject_id_val','subject_id_test','base_train','base_val','base_test', ...
    'mu','sig'};
for ii = 1:numel(requiredRandom)
    assert(isfield(R,requiredRandom{ii}), ...
        'Random-background dataset is missing %s.', requiredRandom{ii});
end

yHardTrain = double(H.y_train(:));
y_val = double(H.y_val(:));
y_test = double(H.y_test(:));
subjectHardTrain = string(H.subject_id_train(:));
subject_id_val = string(H.subject_id_val(:));
subject_id_test = string(H.subject_id_test(:));
baseHardTrain = string(H.base_train(:));
base_val = string(H.base_val(:));
base_test = string(H.base_test(:));

trainSubj = unique(subjectHardTrain, 'stable');
if isfield(H,'valSubj')
    valSubj = string(H.valSubj(:));
else
    valSubj = unique(subject_id_val, 'stable');
end
if isfield(H,'testSubj')
    testSubj = string(H.testSubj(:));
else
    testSubj = unique(subject_id_test, 'stable');
end

trainKeys = lower(strtrim(trainSubj));
valKeys = lower(strtrim(valSubj));
testKeys = lower(strtrim(testSubj));
assert(isempty(intersect(trainKeys,valKeys)) && ...
    isempty(intersect(trainKeys,testKeys)) && ...
    isempty(intersect(valKeys,testKeys)), ...
    'Manoj train/validation/test subjects are not disjoint.');

mHard = matfile(hardDatasetFile);
mRandom = matfile(randomDatasetFile);
szHardTrain = size(mHard,'X_train');
szVal = size(mHard,'X_val');
szTest = size(mHard,'X_test');
C = szHardTrain(2);
T = szHardTrain(3);

assert(szHardTrain(1)==numel(yHardTrain) && ...
    szVal(1)==numel(y_val) && szTest(1)==numel(y_test), ...
    'Hard-negative dataset has an X/label count mismatch.');
assert(szVal(2)==C && szVal(3)==T && szTest(2)==C && szTest(3)==T, ...
    'Hard-negative split dimensions do not match.');

for splitName = {'train','val','test'}
    xName = ['X_' splitName{1}];
    sz = size(mRandom,xName);
    assert(sz(2)==C && sz(3)==T, ...
        'Random-background %s dimensions do not match Manoj data.', xName);
end

%% Pool eligible random backgrounds from ALL old splits by subject
% The older dataset used a different subject split. Pooling its splits is
% safe here because eligibility is determined solely by the Manoj split:
% only Manoj-training subjects are retained.
eligibleSplit = zeros(0,1);
eligibleIndex = zeros(0,1);
eligibleSubject = strings(0,1);
eligibleBase = strings(0,1);

splitNames = {'train','val','test'};
for ss = 1:numel(splitNames)
    suffix = splitNames{ss};
    y = double(R.(['y_' suffix])(:));
    subjects = string(R.(['subject_id_' suffix])(:));
    bases = string(R.(['base_' suffix])(:));
    assert(numel(y)==numel(subjects) && numel(y)==numel(bases), ...
        'Metadata count mismatch in random-background %s split.', suffix);

    use = y==0 & ismember(lower(strtrim(subjects)),trainKeys);
    idx = find(use);
    eligibleSplit = [eligibleSplit; repmat(ss,numel(idx),1)]; %#ok<AGROW>
    eligibleIndex = [eligibleIndex; idx]; %#ok<AGROW>
    eligibleSubject = [eligibleSubject; subjects(idx)]; %#ok<AGROW>
    eligibleBase = [eligibleBase; bases(idx)]; %#ok<AGROW>
end

assert(~isempty(eligibleIndex), ...
    'No random-background epochs were found for Manoj training subjects.');
assert(~any(ismember(lower(strtrim(eligibleSubject)),[valKeys; testKeys])), ...
    'Internal error: validation/test subject entered random training pool.');

nHardNegative = sum(yHardTrain==0);
nHardPositive = sum(yHardTrain==1);
if randomBackgroundFraction==0
    nRandomWanted = 0;
else
    nRandomWanted = round(randomBackgroundFraction/(1-randomBackgroundFraction) ...
        * nHardNegative);
end
nRandom = min(nRandomWanted,numel(eligibleIndex));

rng(rngSeed,'twister');
selectedEligible = sample_subject_balanced(eligibleSubject,nRandom);
selectedSplit = eligibleSplit(selectedEligible);
selectedIndex = eligibleIndex(selectedEligible);
selectedSubject = eligibleSubject(selectedEligible);
selectedBase = eligibleBase(selectedEligible);

% Sort for efficient matfile reads. This changes only training row order.
[~,order] = sortrows([selectedSplit selectedIndex],[1 2]);
selectedSplit = selectedSplit(order);
selectedIndex = selectedIndex(order);
selectedSubject = selectedSubject(order);
selectedBase = selectedBase(order);

fprintf('\nMixed-negative dataset plan:\n');
fprintf('  Manoj train subjects: %d\n',numel(trainSubj));
fprintf('  Reviewer spikes: %d\n',nHardPositive);
fprintf('  Reviewer-rejected candidates: %d\n',nHardNegative);
fprintf('  Eligible random backgrounds: %d\n',numel(eligibleIndex));
fprintf('  Selected random backgrounds: %d (target fraction %.0f%%)\n', ...
    nRandom,100*randomBackgroundFraction);
if nRandom<nRandomWanted
    warning('Only %d of %d requested random backgrounds were available.', ...
        nRandom,nRandomWanted);
end

%% Combined training metadata; validation/test stay unchanged
y_train = [yHardTrain; zeros(nRandom,1)];
subject_id_train = [subjectHardTrain; selectedSubject];
base_train = [baseHardTrain; selectedBase];
negative_source_train = strings(numel(y_train),1);
negative_source_train(y_train==1) = "reviewer_spike";
negative_source_train(1:numel(yHardTrain)) = ...
    replace_hard_sources(yHardTrain);
negative_source_train(numel(yHardTrain)+(1:nRandom)) = "random_background";

random_background_source_split = strings(nRandom,1);
for ss = 1:numel(splitNames)
    random_background_source_split(selectedSplit==ss) = string(splitNames{ss});
end

mu = H.mu;
sig = H.sig;
if isfield(H,'Fs')
    Fs = H.Fs;
else
    Fs = [];
end

actualRandomFraction = nRandom/max(nHardNegative+nRandom,1);
Tsummary = table(numel(y_train),sum(y_train==1),sum(y_train==0), ...
    nHardNegative,nRandom,actualRandomFraction,numel(y_val), ...
    sum(y_val==1),sum(y_val==0),numel(y_test),sum(y_test==1), ...
    sum(y_test==0),numel(trainSubj),numel(valSubj),numel(testSubj), ...
    'VariableNames', {'N_train','N_train_spike','N_train_nospike', ...
    'N_train_hardnegative','N_train_randombackground', ...
    'RandomFractionOfTrainingNegatives','N_val','N_val_spike', ...
    'N_val_nospike','N_test','N_test_spike','N_test_nospike', ...
    'N_subjects_train','N_subjects_val','N_subjects_test'});

buildInfo = struct();
buildInfo.hardDatasetFile = hardDatasetFile;
buildInfo.randomDatasetFile = randomDatasetFile;
buildInfo.randomBackgroundFractionRequested = randomBackgroundFraction;
buildInfo.randomBackgroundFractionActual = actualRandomFraction;
buildInfo.rngSeed = rngSeed;
buildInfo.normalization = ['All arrays use Manoj hard-negative training ', ...
    'mu/sig; random epochs were unnormalized using their source mu/sig ', ...
    'and then renormalized using Manoj mu/sig.'];
buildInfo.splitPolicy = ['Validation/test copied unchanged from Manoj ', ...
    'hard-negative dataset; random backgrounds restricted to Manoj train subjects.'];
buildInfo.created = datestr(now);

dataset = struct();
dataset.storage = 'low_memory_top_level_arrays';
dataset.note = 'Mixed training negatives; unchanged Manoj hard-negative validation/test.';
dataset.trainSubj = trainSubj;
dataset.valSubj = valSubj;
dataset.testSubj = testSubj;
dataset.buildInfo = buildInfo;

if isfile(outFile)
    delete(outFile);
end
save(outFile,'dataset','y_train','y_val','y_test', ...
    'subject_id_train','subject_id_val','subject_id_test', ...
    'base_train','base_val','base_test','negative_source_train', ...
    'random_background_source_split','trainSubj','valSubj','testSubj', ...
    'mu','sig','Fs','Tsummary','buildInfo','-v7.3');

%% Allocate and write arrays
mOut = matfile(outFile,'Writable',true);
nTrain = numel(y_train);
mOut.X_train(nTrain,C,T) = single(0);
mOut.X_val(numel(y_val),C,T) = single(0);
mOut.X_test(numel(y_test),C,T) = single(0);

fprintf('\nCopying existing Manoj train/validation/test arrays...\n');
copy_array_in_batches(mHard,'X_train',mOut,'X_train', ...
    1,szHardTrain(1),batchSize);
copy_array_in_batches(mHard,'X_val',mOut,'X_val', ...
    1,szVal(1),batchSize);
copy_array_in_batches(mHard,'X_test',mOut,'X_test', ...
    1,szTest(1),batchSize);

fprintf('Converting and appending random-background training epochs...\n');
hardMu = reshape(single(H.mu),[1 C 1]);
hardSig = reshape(single(H.sig),[1 C 1]);
randomMu = reshape(single(R.mu),[1 C 1]);
randomSig = reshape(single(R.sig),[1 C 1]);
hardSig(hardSig==0 | ~isfinite(hardSig)) = 1;
randomSig(randomSig==0 | ~isfinite(randomSig)) = 1;

writeAt = szHardTrain(1)+1;
for ss = 1:numel(splitNames)
    localIndices = selectedIndex(selectedSplit==ss);
    xName = ['X_' splitNames{ss}];
    for first = 1:batchSize:numel(localIndices)
        last = min(first+batchSize-1,numel(localIndices));
        idx = localIndices(first:last);
        X = read_rows(mRandom,xName,idx,C,T);
        Xraw = bsxfun(@plus,bsxfun(@times,X,randomSig),randomMu);
        X = bsxfun(@rdivide,bsxfun(@minus,Xraw,hardMu),hardSig);
        n = size(X,1);
        mOut.X_train(writeAt:writeAt+n-1,:,:) = single(X);
        writeAt = writeAt+n;
    end
end
assert(writeAt==nTrain+1,'Did not write the expected number of training rows.');

fprintf('\nSaved mixed-negative dataset:\n%s\n',outFile);
disp(Tsummary);
fprintf('Validation and test are unchanged from the Manoj hard-negative dataset.\n');

%% Local functions
function source = replace_hard_sources(y)
source = strings(numel(y),1);
source(y==1) = "reviewer_spike";
source(y==0) = "reviewer_rejected_candidate";
end

function selected = sample_subject_balanced(subjects,nWanted)
subjects = string(subjects(:));
if nWanted<=0
    selected = zeros(0,1);
    return;
end
u = unique(subjects,'stable');
queues = cell(numel(u),1);
for ii = 1:numel(u)
    idx = find(subjects==u(ii));
    queues{ii} = idx(randperm(numel(idx)));
end
selected = zeros(0,1);
level = 1;
while numel(selected)<nWanted
    subjectOrder = randperm(numel(u));
    added = false;
    for jj = 1:numel(subjectOrder)
        ii = subjectOrder(jj);
        if numel(queues{ii})>=level
            selected(end+1,1) = queues{ii}(level); %#ok<AGROW>
            added = true;
            if numel(selected)>=nWanted
                break;
            end
        end
    end
    if ~added
        break;
    end
    level = level+1;
end
end

function copy_array_in_batches(mSource,sourceName,mDest,destName, ...
    destStart,nRows,batchSize)
for first = 1:batchSize:nRows
    last = min(first+batchSize-1,nRows);
    switch sourceName
        case 'X_train'
            X = single(mSource.X_train(first:last,:,:));
        case 'X_val'
            X = single(mSource.X_val(first:last,:,:));
        case 'X_test'
            X = single(mSource.X_test(first:last,:,:));
        otherwise
            error('Unsupported source array: %s',sourceName);
    end
    outRows = destStart+first-1:destStart+last-1;
    switch destName
        case 'X_train'
            mDest.X_train(outRows,:,:) = X;
        case 'X_val'
            mDest.X_val(outRows,:,:) = X;
        case 'X_test'
            mDest.X_test(outRows,:,:) = X;
        otherwise
            error('Unsupported destination array: %s',destName);
    end
end
end

function X = read_rows(mData,xName,idx,C,T)
idx = idx(:)';
try
    switch xName
        case 'X_train'
            X = single(mData.X_train(idx,:,:));
        case 'X_val'
            X = single(mData.X_val(idx,:,:));
        case 'X_test'
            X = single(mData.X_test(idx,:,:));
        otherwise
            error('Unsupported array: %s',xName);
    end
catch
    X = zeros(numel(idx),C,T,'single');
    for ii = 1:numel(idx)
        switch xName
            case 'X_train'
                X(ii,:,:) = single(mData.X_train(idx(ii),:,:));
            case 'X_val'
                X(ii,:,:) = single(mData.X_val(idx(ii),:,:));
            case 'X_test'
                X(ii,:,:) = single(mData.X_test(idx(ii),:,:));
        end
    end
end
end
