function results = Step13j_Compare_Manoj_vs_FreshCombined
% Compare the fresh combined-data CNN with the original trained Manoj CNN.
opts = struct();
opts.clinicalModelFile = ['/data/MEG/Research/SpikeDetection/DL_modeloutput/', ...
    'model_outputs_gt75_bp5_50_m250_p500/', ...
    'Step13i_model_ManojPlusClinical_fromscratch_SpikeScoutBundle.mat'];
opts.outDir = ['/data/MEG/Research/SpikeDetection/DL_modeloutput/', ...
    'reviewer_supervised_training/manoj_clinical_fromscratch_comparison'];
opts.clinicalModelName = 'Fresh Manoj + clinical CNN (source/patient-balanced)';
results = Step13e_Compare_Manoj_vs_ClinicalFineTune(opts);
end
