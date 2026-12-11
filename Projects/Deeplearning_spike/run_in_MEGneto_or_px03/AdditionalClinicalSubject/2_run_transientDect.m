workDir = '/MEG_data/AHW_SpikeAnalysis/Processed/ClinicalMarkedSpikes/ExpandedClinical_20261210';
if ~isfolder(workDir), mkdir(workDir); end

A = Step0i_Write_Expanded_Clinical_Audit_C(Ccombined, ...
    fullfile(workDir, 'expanded_clinical_audit.csv'));

%%
cd(workDir)
clear Step0d_Run_Clinical_MR3_Review
rehash path
which Step0d_Run_Clinical_MR3_Review

M = Step0d_Run_Clinical_MR3_Review(struct( ...
    'auditFile', A.AuditFile, ...
    'outDir', fullfile(workDir, 'MR3_native'), ...
    'ftRoot', '/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022'));


%%
done = ismember(M.Runs.Status, ["scanned","reused"]);
disp(M.Runs(~done, {'RawFile','Status','Error'}))

%% running the missing data
failedFIF = M.Runs.RawFile(M.Runs.Status == "scan_failed");
assert(numel(failedFIF) == 1, 'Expected exactly one failed FIF.');

S = readtable(A.AuditFile, 'TextType', 'string');
row = S(S.RawFile == failedFIF, :);
assert(height(row) == 1, 'Expected one matching audit row.');

retryDir = fullfile(workDir, 'MR3_retry');
if ~isfolder(retryDir), mkdir(retryDir); end
retryAudit = fullfile(retryDir, 'retry_audit.csv');
writetable(row, retryAudit);

Mretry = Step0d_Run_Clinical_MR3_Review(struct( ...
    'auditFile', retryAudit, ...
    'outDir', retryDir, ...
    'ftRoot', '/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022'));

disp(Mretry.Runs(:, {'Status','Error','Candidates'}))

%% review the clinical spike annotations
mr3Queue = M.ReviewFile;
if exist('Mretry','var') && ~isempty(Mretry.Queue)
    retryQ = Mretry.Queue;
    retryQ.ReviewID = "retry_" + string(retryQ.ReviewID);
    mr3Queue = fullfile(workDir, 'clinical_mr3_review_queue_combined.csv');
    writetable([M.Queue; retryQ], mr3Queue);
end