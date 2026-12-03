function results = Step8c_FineTune_Round03_Human_AutoFB_Background_Unbalanced(opts)
%% ------------------------------------------------------------------------
% Step8h_FineTune_Round03_Human_AutoFB_Background_Unbalanced.m
%
% Fine-tune the June 4 base model using round03 feedback:
%   human spike/no-spike + clean conservative AutoFB + random background.
%
% This is intentionally conservative and writes a new model file.
% -------------------------------------------------------------------------

if nargin < 1 || isempty(opts)
    opts = struct();
end

if ~isfield(opts, 'feedbackFile') || isempty(opts.feedbackFile)
    opts.feedbackFile = '/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500/feedback_round03_human_autofb_clean_plus_background_epochs.mat';
end
if ~isfield(opts, 'outModel') || isempty(opts.outModel)
    opts.outModel = '/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500/Step8_model_feedback_round03_human_autofb_clean_plus_background_finetuned.mat';
end
if ~isfield(opts, 'modelFile') || isempty(opts.modelFile)
    opts.modelFile = '/data/MEG/Research/SpikeDetection/DL_model/Step5_lowmem_CNN1D_bp5_50_m250_p500_20260604_134703.mat';
end
if ~isfield(opts, 'datasetFileOverride') || isempty(opts.datasetFileOverride)
    opts.datasetFileOverride = '/data/MEG/Research/SpikeDetection/DL_model/dataset_DL_ready_win_m250_p500_bp5_50.mat';
end

if ~isfield(opts, 'numEpochs') || isempty(opts.numEpochs)
    opts.numEpochs = 1;
end
if ~isfield(opts, 'learnRate') || isempty(opts.learnRate)
    opts.learnRate = 5e-7;
end
if ~isfield(opts, 'useReplay') || isempty(opts.useReplay)
    opts.useReplay = true;
end
if ~isfield(opts, 'replayPerFeedback') || isempty(opts.replayPerFeedback)
    opts.replayPerFeedback = 2.0;
end
if ~isfield(opts, 'maxReplayPerEpoch') || isempty(opts.maxReplayPerEpoch)
    opts.maxReplayPerEpoch = 2048;
end
if ~isfield(opts, 'balanceReplayClasses') || isempty(opts.balanceReplayClasses)
    opts.balanceReplayClasses = true;
end
if ~isfield(opts, 'balanceFeedbackClasses') || isempty(opts.balanceFeedbackClasses)
    opts.balanceFeedbackClasses = false;
end

results = Step8c2_FineTune_Model_With_Feedback_unbalanced(opts);
end