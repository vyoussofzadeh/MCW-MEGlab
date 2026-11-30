function test_Pipe_meta_Audit4
% Regression tests for metadata provenance, duplicate handling, and cohorts.
% Run with Pipe_meta_Audit4.m on the MATLAB path. Creates synthetic data in a
% new temporary directory. The directory is retained for inspecting outputs.
testRoot = tempname;
mkdir(testRoot);
fprintf('Synthetic audit test directory: %s\n',testRoot);

% 1. Old metadata: agree=valid_epoch must NEVER become clinical ratings.
legacyRoot = fullfile(testRoot,'legacy');
sample = [0;100;200];
agree = [0;1;1];
valid_epoch = logical(agree);
T = table(sample,agree,valid_epoch);
write_meta(legacyRoot,'Adi','old_Run01',T);
write_meta(legacyRoot,'Josh','old_Run01',T);
o = struct('root',legacyRoot,'raters',["Adi","Josh"],'bootstrapSamples',0);
out = Pipe_meta_Audit4(o);
assert(out.summary.MetadataRowsLoaded == 6);
assert(out.summary.UsableUniqueRatings == 0);
assert(out.summary.ConsensusCandidates == 0);
assert(isnan(out.pairGroup.PooledKappa));
assert(isnan(out.pairGroup.MicroAgreeRate));
F = readtable(out.fileAuditCsv,'TextType','string');
assert(all(F.Status == "metadata_only_no_review_label"));
assert(all(F.AgreeVsValidEpoch == "identical_on_finite_rows"));

% 2. True review_label takes precedence even though legacy agree is all 1.
% s1 has 2/4 paired agreements, balanced rater marginals, hence kappa=0.
% Other rows test seed, invalid epoch, nonbinary label, and unreviewed source.
explicitRoot = fullfile(testRoot,'explicit');
sample = [100;200;300;400;0;500;600;700;800];
review_label = [1;1;0;0;0;1;2;1;0];
valid_epoch = [1;1;1;1;0;0;1;1;1];
agree = ones(size(sample));
label_source = repmat("reviewed",numel(sample),1);
label_source(8) = "unreviewed";
A = table(sample,review_label,valid_epoch,agree,label_source);
B = A;
B.review_label(1:4) = [1;0;0;1];
A = [A; A(1,:)]; % identical duplicate: count sample 100 once
conflict = A(9,:);
conflict.review_label = 1;
A = [A; conflict]; % Adi sample 800 conflicts: exclude both Adi rows
write_meta(explicitRoot,'Adi','s1_Run01',A);
write_meta(explicitRoot,'Josh','s1_Run01',B);

% s2 has identical constant labels: agreement=1 but run kappa is undefined.
sample = [100;200];
review_label = [1;1];
valid_epoch = [1;1];
agree = [1;1];
T = table(sample,review_label,valid_epoch,agree);
write_meta(explicitRoot,'Adi','s2_Run01',T);
write_meta(explicitRoot,'Josh','s2_Run01',T);
o = struct('root',explicitRoot,'raters',["Adi","Josh"], ...
    'bootstrapSamples',100,'randomSeed',11);
before = rng;
out = Pipe_meta_Audit4(o);
assert(isequal(before,rng), 'Audit changed the caller global random stream.');
assert(out.summary.UsableUniqueRatings == 13);
assert(out.summary.CandidatesWithRatings == 7);
assert(out.summary.CandidatesWithAtLeastTwoRatings == 6);
assert(out.summary.ConsensusCandidates == 4);
assert(out.summary.TiedCandidates == 2);
assert(out.summary.DuplicateRowsCollapsed == 1);
assert(out.summary.ConflictingDuplicateRowsExcluded == 2);
assert(out.pairGroup.NOverlap == 6);
assert(abs(out.pairGroup.MicroAgreeRate - 2/3) < 1e-12);
assert(abs(out.pairGroup.PooledKappa - 0.25) < 1e-12);
assert(out.pairGroup.NRunsWithDefinedKappa == 1);
assert(abs(out.pairGroup.WeightedRunKappa) < 1e-12);
assert(isfinite(out.pairGroup.AgreeCI95Low));
R = readtable(out.runPairsCsv,'TextType','string');
assert(isnan(R.Kappa(R.Subject=="s2")));
assert(R.AgreeRate(R.Subject=="s2") == 1);
D = readtable(out.duplicatesCsv,'TextType','string');
assert(any(D.Status=="conflicting_rating_excluded"));
assert(any(D.Status=="identical_duplicates_collapsed"));
E = readtable(out.exclusionsCsv,'TextType','string');
assert(any(E.ExclusionReason=="invalid_or_seed_sample"));
assert(any(E.ExclusionReason=="invalid_or_unknown_epoch"));
assert(any(E.ExclusionReason=="missing_or_nonbinary_review_label"));
assert(any(E.ExclusionReason=="unreviewed_or_invalid_label_source"));
U = readtable(out.ratingsCsv,'TextType','string');
assert(all(U.Sample > 0 & U.ValidEpoch == 1 & ismember(U.ReviewLabel,[0 1])));
assert(~any(U.Rater=="Adi" & U.Subject=="s1" & U.Sample==800));

% 3. Cohort filter is explicit and applies before estimating agreement.
o.subjectIds = "S1"; % IDs are compared after lowercase/whitespace normalization
o.expectedSubjectCount = 1;
outOne = Pipe_meta_Audit4(o);
assert(outOne.summary.SubjectsWithMetadata == 1);
assert(outOne.summary.UsableUniqueRatings == 9);
assert(outOne.pairGroup.NOverlap == 4);
assert(abs(outOne.pairGroup.PooledKappa) < 1e-12);
assert(outOne.pairGroup.CIStatus == "fewer_than_two_subjects");
assert(~strcmp(outOne.outDir,out.outDir),'Outputs should not overwrite previous audits.');
o.expectedSubjectCount = 44;
expect_failure(@() Pipe_meta_Audit4(o),'expected 44');

% 4. Read only subject IDs from cohort MAT; report absent cohort members.
o = rmfield(o,{'subjectIds','expectedSubjectCount'});
trainSubj = {'s1'};
valSubj = {'s_missing'};
testSubj = {'s2'};
cohortFile = fullfile(testRoot,'cohort.mat');
save(cohortFile,'trainSubj','valSubj','testSubj');
o.cohortDatasetFile = cohortFile;
o.expectedSubjectCount = 3;
outMat = Pipe_meta_Audit4(o);
S = readtable(outMat.subjectsCsv,'TextType','string');
assert(height(S)==3);
assert(~S.HasMetadata(S.Subject=="s_missing"));
assert(~S.HasUsableRatings(S.Subject=="s_missing"));
assert(outMat.summary.UsableUniqueRatings==13);

% 5. review_label alone is insufficient without validity metadata.
missingRoot = fullfile(testRoot,'missing_validity');
sample = [100;200]; review_label = [0;1];
T = table(sample,review_label);
write_meta(missingRoot,'Adi','s1_Run01',T);
write_meta(missingRoot,'Josh','s1_Run01',T);
o = struct('root',missingRoot,'raters',["Adi","Josh"],'bootstrapSamples',0);
outMissing = Pipe_meta_Audit4(o);
assert(outMissing.summary.UsableUniqueRatings==0);
F = readtable(outMissing.fileAuditCsv,'TextType','string');
assert(all(F.Status=="missing_valid_epoch_flag"));

% 6. An empty input root remains a valid zero-coverage audit.
emptyRoot = fullfile(testRoot,'empty'); mkdir(emptyRoot);
o.root = emptyRoot;
outEmpty = Pipe_meta_Audit4(o);
assert(outEmpty.summary.FilesFound==0);
assert(outEmpty.summary.UsableUniqueRatings==0);
assert(height(outEmpty.pairGroup)==1);
assert(isnan(outEmpty.pairGroup.PooledKappa));
fprintf('\nAll Pipe_meta_Audit4 regression tests passed.\n');
end

function write_meta(root,rater,base,T)
folder = fullfile(root,rater,'meta_files');
if ~isfolder(folder), mkdir(folder); end
fn = fullfile(folder,[base '_' rater '_meta_data.txt']);
writetable(T,fn,'FileType','text','Delimiter','\t');
end

function expect_failure(f,fragment)
failed = false;
try
    f();
catch ME
    failed = contains(ME.message,fragment);
end
assert(failed,'Expected a failure containing: %s',fragment);
end
