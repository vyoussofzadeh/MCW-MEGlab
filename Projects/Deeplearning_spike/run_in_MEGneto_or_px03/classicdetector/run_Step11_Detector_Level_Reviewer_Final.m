%% run_Step11_Detector_Level_Reviewer_Final.m
% Fair detector-level validation against reviewer-final events.
%
% This runs detectors on the same reviewed raw FIF files, then scores each
% detector's event stream against reviewer-final events within 200 ms.

clc;

%% ------------------------- Candidate generation --------------------------
optsRun = struct();
optsRun.validationEventMat = '/MEG_data/AHW_SpikeAnalysis/Processed/reviewer_validation/Validation_Event_Set.mat';
optsRun.outRoot = '/MEG_data/AHW_SpikeAnalysis/Processed/reviewer_validation/detector_level';
optsRun.ftRoot = '/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022';

% Classic detector settings. Use z=6 to match the MEGclinic dialog example.
optsRun.runClassic = true;
optsRun.classicZThresh = 6;
optsRun.classicSpikeBand = [5 50];
optsRun.classicStatsWinSec = 2;
optsRun.classicStatsWinType = 'global';
optsRun.classicMinIntervalSec = 0.20;

% CNN detector settings.
optsRun.runCnnBase = true;
optsRun.baseModelFile = '/data/MEG/Research/SpikeDetection/DL_model/Step5_lowmem_CNN1D_bp5_50_m250_p500_20260604_134703.mat';
optsRun.modelProbThreshold = 0.75;
optsRun.modelRefineToGfpPeak = true;
optsRun.modelUseRefinedTimeForEvent = true;

% Optional: enable only if the Step8j model is available on this server.
optsRun.runCnnStep8j = false;
optsRun.step8jModelFile = '/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500/Step8j_model_feedback_round03_human_autofb_background_multiepoch_conservative_finetuned.mat';

optsRun.overwrite = false;
optsRun.stopOnError = false;
optsRun.maxFiles = inf;

RunLog = Step11a_Run_Detectors_For_Reviewer_Final_Raws(optsRun);

%% ------------------------- Event-level scoring ---------------------------
optsEval = struct();
optsEval.validationEventMat = optsRun.validationEventMat;
optsEval.outDir = optsRun.outRoot;
optsEval.detectorRoot = optsRun.outRoot;
optsEval.ftRoot = optsRun.ftRoot;
optsEval.matchToleranceSec = 0.200;
optsEval.mergeDetectionsSec = 0.050;
optsEval.countMissingDetectorRunsAsFN = false;

Results = Step11b_Evaluate_Detector_Level_Reviewer_Final(optsEval);
