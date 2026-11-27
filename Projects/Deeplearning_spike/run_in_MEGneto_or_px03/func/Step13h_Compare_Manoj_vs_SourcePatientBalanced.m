function results = Step13h_Compare_Manoj_vs_SourcePatientBalanced
% Compare the balanced fine-tuning checkpoint with the original Manoj CNN.
% Thresholds are chosen on validation only, then applied to the fixed test set.
opts = struct();
opts.clinicalModelFile = ['/data/MEG/Research/SpikeDetection/DL_modeloutput/', ...
    'model_outputs_gt75_bp5_50_m250_p500/', ...
    'Step13g_model_ManojPlusClinical_sourcePatientBalanced_SpikeScoutBundle.mat'];
opts.outDir = ['/data/MEG/Research/SpikeDetection/DL_modeloutput/', ...
    'reviewer_supervised_training/manoj_clinical_sourcePatientBalanced_comparison'];
opts.clinicalModelName = 'Manoj + clinical, source/patient-balanced fine-tuning';
results = Step13e_Compare_Manoj_vs_ClinicalFineTune(opts);
end
