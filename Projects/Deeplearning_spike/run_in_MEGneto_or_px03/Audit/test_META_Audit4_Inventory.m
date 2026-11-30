function test_META_Audit4_Inventory
% Synthetic regression tests. No patient data; temporary fixtures retained.
testRoot = tempname; mkdir(testRoot);
fprintf('Inventory fixtures: %s\n',testRoot);
Base = [repmat("alpha_person_Run01",4,1);repmat("beta_person_Run01",2,1);"unknown_filename"];
Subject = [repmat("alpha_person",4,1);repmat("beta_person",2,1);""];
Sample = [0;0;100;100;200;200;50];
ValidEpoch = [0;0;1;1;1;1;NaN];
InCohort = [true(4,1);false(3,1)];
All = table(Base,Subject,Sample,ValidEpoch,InCohort);
Subject = ["alpha_person";"alpha_person";"beta_person";"";"gamma_person"];
Base = ["alpha_person_Run01";"alpha_person_Run01";"beta_person_Run01"; ...
    "unknown_filename";"gamma_person_Run01"];
Rater = ["Adi";"Josh";"Adi";"Adi";"Josh"];
Status = [repmat("metadata_only_no_review_label",4,1);"read_or_parse_failed"];
NRows = [2;2;2;1;0]; HasReviewLabel = false(5,1);
InCohort = [true;true;false;false;false];
F = table(Subject,Base,Rater,Status,NRows,HasReviewLabel,InCohort);
ids = ["alpha_person";"delta_person";"absent_person"];
o.modelPlanFile = '';
I = META_Audit4_Inventory(All,F,o,ids,true);
assert(~I.hasPlan && isempty(I.modelBySubject));
assert(all(isnan(I.initialBySubject.PlanSubject)));
S = I.initialSummary;
assert(isequal(S.Subjects,[3;1]));
assert(isequal(S.MetadataRows,[7;4]));
assert(isequal(S.CandidateKeys,[3;1])); % repeated reviewers and rows count once
assert(isequal(S.ValidEpochCandidateKeys,[2;1]));
assert(S.UnparsedSubjectFiles(1)==1 && S.ReadFailedFiles(1)==1);
assert(S.RowsWithInvalidSample(1)==2 && S.RowsWithUnknownValidity(1)==1);

% CSV with long underscores and a quoted comma in a path must retain row 1.
Subject = ["ALPHA_PERSON";"alpha_person";"delta_person";"delta_person";"beta_person"];
Base = [repmat("alpha_person_Run01_raw_t_sss",2,1); ...
    repmat("delta_person_Run02_raw_t_sss",2,1);"beta_person_Run01_raw_t_sss"];
RawFile = "/synthetic/path_with_underscores," + Base + ".fif";
Kind = ["reviewer_spike";"random_background";"reviewer_spike";"random_background";"reviewer_spike"];
Label = [1;0;1;0;1]; CenterSample = [100;200;100;200;100];
Split = ["train";"train";"test";"test";"val"];
ExtractStatus = ["ok";"ok";"ok";"raw_load_failed";"ok"];
Plan = table(Base,RawFile,Kind,Label,CenterSample,Subject,Split,ExtractStatus);
o.modelPlanFile = fullfile(testRoot,'model_plan.csv');
writetable(Plan,o.modelPlanFile,'Delimiter',',');
I = META_Audit4_Inventory(All,F,o,ids,true);
assert(I.planAudit.PlanRowsLoaded==5 && I.planAudit.PlanRowsInScope==4);
assert(I.planAudit.PlanSubjectsOutsideCohort==1 && I.planAudit.CohortSubjectsMissingPlan==1);
S = I.modelBySplit(I.modelBySplit.Split=="total",:);
assert(S.Subjects==2 && S.PlannedEpochs==4 && S.ExtractedEpochs==3);
assert(S.ExtractedSpikeEpochs==2 && S.ExtractedBackgroundEpochs==1 && S.NotExtractedEpochs==1);
D = I.modelBySubject(I.modelBySubject.Subject=="delta_person",:);
assert(D.MetadataFiles==0 && D.PlannedEpochs==2 && D.ExtractedEpochs==1);
D = I.modelBySubject(I.modelBySubject.Subject=="absent_person",:);
assert(D.PlannedEpochs==0 && D.Split=="no_plan_rows");
assert(sum(I.modelBySubject.ExtractedEpochs)==S.ExtractedEpochs);
assert(sum(I.modelBySplit.PlannedEpochs(1:3))==S.PlannedEpochs);
assert(I.initialBySubject.PlanSubject(I.initialBySubject.Subject=="delta_person")==1);

% MAT import reads only top-level Plan. No cohort restriction keeps all rows.
o.modelPlanFile = fullfile(testRoot,'model_plan.mat');
unrelated = ones(2); %#ok<NASGU>
save(o.modelPlanFile,'Plan','unrelated');
J = META_Audit4_Inventory(All,F,o,strings(0,1),false);
assert(J.planAudit.PlanRowsInScope==5 && J.modelBySplit.PlannedEpochs(end)==5);

% Duplicate model epochs are flagged, never silently dropped.
Plan = [Plan;Plan(1,:)]; save(o.modelPlanFile,'Plan');
J = META_Audit4_Inventory(All,F,o,ids,true);
assert(J.planAudit.DuplicateEpochRowsInScope==1 && J.planAudit.PlanRowsInScope==5);
Plan(end,:) = [];

% Split leakage, malformed headers and non-background negatives must fail.
bad = Plan; bad.Split(2) = "val";
badFile = fullfile(testRoot,'bad.csv'); writetable(bad,badFile);
badOpts.modelPlanFile = badFile;
expect_failure(@() META_Audit4_Inventory(All,F,badOpts,ids,true),'multiple splits');
writetable(Plan,badFile,'WriteVariableNames',false);
expect_failure(@() META_Audit4_Inventory(All,F,badOpts,ids,true),'Expected model-plan columns');
bad = Plan; bad.Kind(2) = "rejected_candidate"; writetable(bad,badFile);
expect_failure(@() META_Audit4_Inventory(All,F,badOpts,ids,true),'non-background kinds');
bad = Plan; bad.CenterSample(1) = NaN; writetable(bad,badFile);
expect_failure(@() META_Audit4_Inventory(All,F,badOpts,ids,true),'finite numeric');

% End-to-end integration: legacy reviewer labels stay unusable while model
% epoch counts are available, including a cohort subject absent from metadata.
metaRoot = fullfile(testRoot,'legacy');
sample = [0;100]; agree = [0;1]; valid_epoch = [0;1];
T = table(sample,agree,valid_epoch);
for rater = ["Adi","Josh"]
    folder = fullfile(metaRoot,char(rater),'meta_files'); mkdir(folder);
    writetable(T,fullfile(folder,['alpha_person_Run01_' char(rater) '_meta_data.txt']), ...
        'FileType','text','Delimiter','\t');
end
opts = struct('root',metaRoot,'raters',["Adi","Josh"],'bootstrapSamples',0, ...
    'subjectIds',ids,'expectedSubjectCount',3,'modelPlanFile',fullfile(testRoot,'model_plan.csv'));
out = Pipe_meta_Audit4(opts);
assert(out.summary.UsableUniqueRatings==0);
assert(out.inventory.modelBySplit.ExtractedEpochs(end)==3);
assert(isfile(out.initialSubjectsCsv) && isfile(out.modelSubjectsCsv) && isfile(out.modelSplitsCsv));
assert(contains(fileread(out.reportTxt),'Initial availability and model dataset inventory'));
fprintf('All metadata inventory regression tests passed.\n');
end

function expect_failure(f,fragment)
failed = false;
try, f(); catch ME, failed = contains(ME.message,fragment); end
assert(failed,'Expected failure containing: %s',fragment);
end
