function result = Step14a_Build_SpikeVsBackground_EvaluationC(opts)
% Build an EVALUATION-ONLY MAT: held-out reviewer spikes versus sampled background.
% Required: datasetFile, allClinicalMarksFile, outFile.
% Options: dryRun=true, seed=20261104, guardSec=1, spacingSec=1.
% Background is matched to positive count within each recording. It is sampled,
% unreviewed background, not clinically confirmed non-spike data.
assert(all(isfield(opts,{'datasetFile','allClinicalMarksFile','outFile'})), ...
    'Supply datasetFile, allClinicalMarksFile, and outFile.');
defaults = struct('dryRun',true,'seed',20261104,'guardSec',1,'spacingSec',1);
fields = fieldnames(defaults);
for k=1:numel(fields)
    if ~isfield(opts,fields{k}), opts.(fields{k})=defaults.(fields{k}); end
end
assert(isfile(opts.datasetFile),'Reference dataset missing: %s',opts.datasetFile);
assert(isfile(opts.allClinicalMarksFile),'Clinical mark inventory missing: %s',opts.allClinicalMarksFile);
assert(opts.guardSec>=0 && opts.spacingSec>=0.75,'Invalid background timing settings.');
D = load(opts.datasetFile,'buildInfo','preprocessSpec','normalizationC','chanLabels', ...
    'RunRecords','EventPlan','y_val','y_test','subject_id_train','subject_id_val', ...
    'subject_id_test','base_val','base_test','event_uid_val','event_uid_test');
assert(D.buildInfo.complete && strcmp(D.normalizationC.version,'run_type_robust_v1') && ...
    isequal(D.buildInfo.windowSec,[-0.25 0.5]) && ...
    (isequal(D.preprocessSpec.bpFreq,[1 70]) || isequal(D.preprocessSpec.bpFreq,[5 50])), ...
    'Expected a completed Normalization C reference dataset.');
trainSubjects = subject_key(D.subject_id_train);
assert(isempty(intersect(trainSubjects,subject_key(D.subject_id_val))) && ...
    isempty(intersect(trainSubjects,subject_key(D.subject_id_test))) && ...
    isempty(intersect(subject_key(D.subject_id_val),subject_key(D.subject_id_test))), ...
    'The reference subject partitions overlap.');

P = D.EventPlan;
parts = cell(2,1);
splits = ["val","test"];
source = matfile(opts.datasetFile);
for k=1:numel(splits)
    split = splits(k);
    y = double(D.("y_"+split)(:));
    sourceRows = find(y==1);
    T = sortrows(P(P.Keep & string(P.Split)==split & P.Label==1,:),'SplitRow');
    uid = string(D.("event_uid_"+split)(:));
    sid = string(D.("subject_id_"+split)(:));
    assert(isequal(double(T.SplitRow),sourceRows) && ...
        isequal(string(T.EventUID),uid(sourceRows)) && ...
        isequal(string(T.Subject),sid(sourceRows)) && ...
        isequal(size(source,char("X_"+split)),[numel(y),306,151]), ...
        'Positive provenance does not align with saved %s epochs.',split);
    parts{k} = table(repmat(split,height(T),1),double(T.SplitRow), ...
        string(T.EventUID),string(T.Subject),string(T.Base),string(T.RawFile),double(T.OnsetSec), ...
        'VariableNames',{'Split','SourceEpochRow','EventUID','Subject','Base','RawFile','OnsetSec'});
    fprintf('%s benchmark: %d spikes + %d backgrounds, %d subjects, %d runs.\n', ...
        split,height(T),height(T),numel(unique(T.Subject)),numel(unique(T.RawFile)));
    fprintf('  Subjects without positive epochs omitted from this balanced benchmark: %d\n', ...
        numel(setdiff(unique(sid),unique(string(T.Subject)))));
end
positivePlan = vertcat(parts{:});
result = struct('outFile',char(opts.outFile),'nVal',2*height(parts{1}), ...
    'nTest',2*height(parts{2}),'dryRun',opts.dryRun);
assert(all(isfile(positivePlan.RawFile)),'An evaluation recording is unavailable on this host.');
if opts.dryRun
    fprintf('Evaluation-only dry run. No training examples will be sampled or written.\n');
    return
end
ftRoot = '/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022';
assert(startsWith(which('ft_read_header'),[ftRoot filesep]) && ...
    startsWith(which('fiff_find_evoked'),[ftRoot filesep]), ...
    'Use the clean FieldTrip 2022 path and the memory-batched C run reader.');
prepareFile = which('SpikeScout_Prepare_Run_C');
assert(~isempty(prepareFile) && contains(fileread(prepareFile),'channelBatchSize'), ...
    'Install the memory-batched SpikeScout_Prepare_Run_C before extraction.');
A = readtable(opts.allClinicalMarksFile,'TextType','string');
assert(all(ismember({'raw_file','onset_local_seconds'},A.Properties.VariableNames)), ...
    'Expected all_clinical_marks.csv.');
clinicalOnsets = str2double(string(A.onset_local_seconds));
working = [char(opts.outFile) '.building.mat'];
assert(~isfile(opts.outFile) && ~isfile(working),'Choose a fresh evaluation output filename.');
evalInfo = struct('evaluationOnly',true,'complete',false,'sourceDataset',char(opts.datasetFile), ...
    'seed',opts.seed,'guardSec',opts.guardSec,'spacingSec',opts.spacingSec, ...
    'negativeDefinition','sampled_unreviewed_background','matching','one_background_per_positive_per_run');
preprocessSpec = D.preprocessSpec;
normalizationC = D.normalizationC;
chanLabels = D.chanLabels;
FsModel = 200; Fs = 200;
save(working,'evalInfo','preprocessSpec','normalizationC','chanLabels','FsModel','Fs','-v7.3');
M = matfile(working,'Writable',true);
rngState = rng;
restoreRng = onCleanup(@() rng(rngState));
rng(opts.seed,'twister');
recordPaths = string(cellfun(@(r) r.rawFile,D.RunRecords,'UniformOutput',false));
rowsOut = cell(2,1);
runAudit = cell(0,6);

for k=1:numel(splits)
    split = splits(k);
    T = parts{k};
    nSpike = height(T);
    assert(nSpike>0,'The selected split has no spikes.');
    xVar = char("X_"+split);
    M.(xVar)(2*nSpike,306,151) = single(0);
    for first=1:64:nSpike
        dest = first:min(first+63,nSpike);
        ix = T.SourceEpochRow(dest);
        % Scalar source reads support noncontiguous positive row indices in matfile.
        X = zeros(numel(dest),306,151,'single');
        for j=1:numel(ix)
            X(j,:,:) = source.(xVar)(ix(j),1:306,1:151);
        end
        M.(xVar)(dest,1:306,1:151) = X;
    end
    clear X
    B = T([],:);
    rawFiles = unique(T.RawFile,'stable');
    for r=1:numel(rawFiles)
        pos = T(T.RawFile==rawFiles(r),:);
        assert(numel(unique(pos.Subject))==1 && numel(unique(pos.Base))==1, ...
            'A reference run has inconsistent subject/base metadata.');
        hit = find(recordPaths==rawFiles(r));
        assert(isscalar(hit),'Expected one reference preprocessing record per evaluation run.');
        prep = D.RunRecords{hit}.options;
        prep.bpFreq = D.preprocessSpec.bpFreq;
        prep.lineNoiseMethod = D.preprocessSpec.lineNoiseMethod;
        prep.lineFrequency = D.preprocessSpec.lineFrequency;
        prep.channelLabels = D.chanLabels;
        fprintf('Evaluation %s run %d/%d, target %d background epochs.\n', ...
            split,r,numel(rawFiles),height(pos));
        prepared = SpikeScout_Prepare_Run_C(char(rawFiles(r)),prep);
        assert(isequal(prepared.options.bpFreq,D.preprocessSpec.bpFreq) && ...
            strcmp(prepared.options.lineNoiseMethod,D.preprocessSpec.lineNoiseMethod), ...
            'Evaluation preprocessing differs from the reference dataset.');
        duration = (size(prepared.data,2)-1)/prepared.Fs;
        firstCenter = prep.edgeGuardSec+0.25+rand*opts.spacingSec;
        centers = (firstCenter:opts.spacingSec:duration-prep.edgeGuardSec-0.50)';
        centers = round(centers*200)/200;
        known = [double(P.OnsetSec(string(P.RawFile)==rawFiles(r))); ...
            clinicalOnsets(string(A.raw_file)==rawFiles(r))];
        assert(all(isfinite(known)),'Known annotation timing needs resolution.');
        for j=1:numel(known)
            centers(centers+0.5>=known(j)-opts.guardSec & ...
                centers-0.25<=known(j)+opts.guardSec)=[];
        end
        good = false(numel(centers),1);
        for j=1:numel(centers)
            sample = round(centers(j)*200)+1;
            good(j) = all(prepared.goodSamples(sample-50:sample+100));
        end
        centers = centers(good);
        if numel(centers)<height(pos)
            error(['Evaluation sampling shortfall: %s needs %d backgrounds but has %d. ' ...
                'The final file was not published; preserve the timing guard when resolving this.'], ...
                rawFiles(r),height(pos),numel(centers));
        end
        centers = sort(centers(randperm(numel(centers),height(pos))));
        [X,audit] = SpikeScout_Epochs_C(prepared,centers,[-0.25 0.5]);
        assert(all(audit.Keep),'An evaluation background failed the extraction quality mask.');
        dest = nSpike+height(B)+(1:numel(centers));
        M.(xVar)(dest,1:306,1:151) = X;
        uids = "eval_background_"+split+"_"+string(opts.seed)+"_"+ ...
            string(r)+"_"+string(round(centers*200));
        batch = table(repmat(split,numel(centers),1),nan(numel(centers),1), ...
            uids,repmat(pos.Subject(1),numel(centers),1),repmat(pos.Base(1),numel(centers),1), ...
            repmat(rawFiles(r),numel(centers),1),centers,'VariableNames',T.Properties.VariableNames);
        B = [B;batch];
        runAudit(end+1,:) = {split,rawFiles(r),height(pos),numel(centers), ...
            prepared.normalization.scaleMag,prepared.normalization.scaleGrad};
        clear X prepared
    end
    assert(height(B)==nSpike,'The balanced background count is incomplete.');
    E = [T;B];
    E.EpochRow = (1:height(E))';
    E.Kind = [repmat("reviewer_spike",nSpike,1);repmat("sampled_background",height(B),1)];
    E.Label = [ones(nSpike,1);zeros(height(B),1)];
    metadata = struct();
    metadata.("y_"+split) = E.Label;
    metadata.("subject_id_"+split) = cellstr(E.Subject);
    metadata.("base_"+split) = cellstr(E.Base);
    metadata.("event_uid_"+split) = E.EventUID;
    metadata.("kind_"+split) = cellstr(E.Kind);
    save(working,'-struct','metadata','-append');
    rowsOut{k} = E;
end
clear M source
EvaluationEpochs = vertcat(rowsOut{:});
RunSummary = cell2table(runAudit,'VariableNames', ...
    {'Split','RawFile','NSpike','NBackground','ScaleMag','ScaleGrad'});
evalInfo.complete = true;
save(working,'EvaluationEpochs','RunSummary','evalInfo','-append');
assert(~isfile(opts.outFile),'The final destination appeared during extraction.');
[ok,msg] = movefile(working,opts.outFile);
assert(ok,'Could not finalize the evaluation file: %s',msg);
writetable(EvaluationEpochs,[char(opts.outFile) '.events.csv']);
fprintf('Saved EVALUATION-ONLY spike/background dataset: %s\n',opts.outFile);
end

function key = subject_key(x)
key = regexprep(lower(strtrim(string(x))),'_run_?\d+.*$','');
key = regexprep(key,'[^a-z0-9]','');
end