clear

addpath('/MEG_data/LAB_MEMBERS/Vahab/Github/MCW-MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/run_in_MEGneto_or_px03/func')
addpath('/MEG_data/LAB_MEMBERS/Vahab/Github/MCW-MEGlab/MCW_MEGlab_git/Projects/Deeplearning_spike/run_in_MEGneto_or_px03/pipeline')

Step0_Audit_Recent_Clinical_Marked_Spikes

%%
% Audit saved:
% /MEG_data/AHW_SpikeAnalysis/Processed/ClinicalMarkedSpikes/recent_clinical_marked_spikes_audit_20261125_155819.csv
% Eligible annotated positive files: 268
% Files with detector candidates also available: 149
% Unique clinical subjects: 59
% Potential duplicate processing variants: 17
% Next: inspect annotation descriptions and retain only confirmed epileptiform-spike marks before extracting training epochs.

%% run classic spike detector to derive no-spike data

ftRoot = '/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022';
addpath(ftRoot, '-begin')
ft_defaults
addpath(fullfile(ftRoot, 'external', 'mne'), '-begin')

which ft_read_header
which fiff_read_epochs

% mr3Opts.maxRuns = 2;
% R = Step0d_Run_Clinical_MR3_Review(mr3Opts);
% disp(R.Runs(R.Runs.CandidateEve ~= "", ...
%     {'DetectorHz','Candidates','CandidateEve'}))

mr3Opts.maxRuns = Inf;
Rfull = Step0d_Run_Clinical_MR3_Review(mr3Opts);

disp(groupcounts(Rfull.Runs, 'Status'))
disp(Rfull.ReviewFile)

%%
poolDir = '/MEG_data/AHW_SpikeAnalysis/Processed/ClinicalMarkedSpikes/BDIP_20261103_152842';

pilotQueue = fullfile( ...
    '/MEG_data/AHW_SpikeAnalysis/Processed/ClinicalMarkedSpikes/MR3_native_20261125_155819', ...
    'tp55452bf4_d63e_4d1a_8b8f_6cd9e56206f7', ...
    'clinical_mr3_review_queue.csv');

opts = struct( ...
    'datasetFile', fullfile(poolDir, 'dataset_ManojPlusClinical_bp1_70_notch59_61_20261103_155918.mat'), ...
    'allClinicalMarksFile', fullfile(poolDir, 'all_clinical_marks.csv'), ...
    'mr3ReviewFile', pilotQueue, ...
    'maxPerRun', 12);

%%
clear Step0e_Prepare_Clinical_MR3_Review_C
P = Step0e_Prepare_Clinical_MR3_Review_C(opts);
disp(P.ReviewFile)

%%
clear SpikeScout_Prepare_Run_C Step13q_Add_Reviewed_Clinical_NoSpike_C
which SpikeScout_Prepare_Run_C

extractOpts.parityOnly = true;
Pcheck = Step13q_Add_Reviewed_Clinical_NoSpike_C(extractOpts);

%% data extraction (spike and no-spike, annotations vs. events-annotations)
clear Step13q_Add_Reviewed_Clinical_NoSpike_C
extractOpts.parityOnly = false;
extractOpts.dryRun = false;
E = Step13q_Add_Reviewed_Clinical_NoSpike_C(extractOpts);

%% stoped - running this to complete the rest of the analyses
clear Step13q_Add_Reviewed_Clinical_NoSpike_C
extractOpts.skipParityFailedRecordings = true;
E = Step13q_Add_Reviewed_Clinical_NoSpike_C(extractOpts);

disp(E.ParityExcludedRecordings)

%%
expandedFile = '/MEG_data/AHW_SpikeAnalysis/Processed/ClinicalMarkedSpikes/MR3_native_20261125_155819/tp55452bf4_d63e_4d1a_8b8f_6cd9e56206f7/tp9c3e40d8_30e6_455c_b81d_e4c6b806ddc4/ManojPlusClinical_MR3_reference_no_spike.mat';
S = Step13s_Select_Clinical_NoSpike_Training_C(expandedFile);
disp(S.Summary)
disp(S.DatasetFile)

%% or
S = Step13s_Select_Clinical_NoSpike_Training_C(E.outFile);
disp(S.Summary)
disp(S.DatasetFile)

%%
auditFile = ['/MEG_data/AHW_SpikeAnalysis/Processed/ClinicalMarkedSpikes/' ...
    'recent_clinical_marked_spikes_audit_20261103_150251.csv'];
manojDatasetFile = ['/MEG_data/AHW_SpikeAnalysis/Processed/' ...
    'Spike-NoSpike_Mat_files_candidateRejected/' ...
    'dataset_Manoj_RunTypeRobust_bp1_70_notch59_61_20261102_183035.mat'];

A = readtable(auditFile, 'TextType', 'string');
D = load(manojDatasetFile, 'subject_id_val', 'subject_id_test');

normalizeID = @(x) regexprep(lower(strtrim(string(x))), '[^a-z0-9]', '');
clinicalID = normalizeID(A.SubjectId);
heldOutID = normalizeID([D.subject_id_val(:); D.subject_id_test(:)]);

hasRaw = ismember(lower(string(A.RawFound)), ["1", "true"]);
overlap = ismember(clinicalID, heldOutID);
reviewRows = hasRaw & ~overlap & clinicalID ~= "";

fprintf('Subjects with matching recordings: %d\n', ...
    numel(unique(clinicalID(hasRaw))));
fprintf('Subjects matching validation or test IDs: %d\n', ...
    numel(unique(clinicalID(hasRaw & overlap))));
fprintf('Remaining subjects for review: %d\n', ...
    numel(unique(clinicalID(reviewRows))));
fprintf('Remaining distinct run keys: %d\n', ...
    numel(unique(A.RunKey(reviewRows))));

%%
opts.pythonExe = '/usr/local/miniconda3/bin/python3';

[status, msg] = system(sprintf([ ...
    '"%s" -c "import sys; assert sys.version_info >= (3, 7), sys.version; ' ...
    'import mne, h5py, numpy, matplotlib, scipy; ' ...
    'assert callable(mne.read_events) and callable(mne.read_annotations) ' ...
    'and callable(mne.io.read_raw_fif); print(sys.executable); print(sys.version)" 2>&1'], ...
    opts.pythonExe));
disp(msg)
assert(status == 0, 'The Python 3 check failed. See the message above.');

outDir = Step0b_Pool_Recent_Clinical_Marked_Spikes(opts);



