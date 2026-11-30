clear functions
rehash path

%%
Step1_Recreate_Manoj_CandidateLabels

disp(Tlog(:, {'Base','NAcceptedAnnotations', ...
    'NSpikeSaved','NNoSpikeSaved'}))

fprintf('\nSaved spike epochs: %d\n',sum(Tlog.NSpikeSaved));
fprintf('Saved no-spike epochs: %d\n',sum(Tlog.NNoSpikeSaved));
fprintf('Total saved epochs: %d\n', ...
    sum(Tlog.NSpikeSaved)+sum(Tlog.NNoSpikeSaved));

subjectID = regexprep(string(Tlog.Base), '_Run\d+.*$', '');
subjects = unique(subjectID);

fprintf('\nNumber of subjects: %d\n', numel(subjects));
disp(subjects)
length(subjects)

%%
Step4_Build_Spk_NoSpk_ManojOnly_bp
Step5_Copy_ManojOnly_Dataset_To_Squiggles