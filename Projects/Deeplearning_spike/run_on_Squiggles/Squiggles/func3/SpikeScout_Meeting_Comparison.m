function [Shared, Inventory, Other] = SpikeScout_Meeting_Comparison(outDir, runLive, full5to50Model)
% Meeting summary of the tested SpikeScout experiments.
%
%   [Shared, Inventory, Other] = SpikeScout_Meeting_Comparison;
%   [Shared, Inventory, Other] = SpikeScout_Meeting_Comparison([], true);
%   [Shared, Inventory, Other] = SpikeScout_Meeting_Comparison([], true, newModelFile);
%
% Default mode uses the reported results. Live mode on Squiggles requires
% Step14f_Compare_CNNs_On_Reviewer_CandidatesC and the saved MAT files.
% Pass the completed full 5-50 Hz model as the optional third argument.
% The live comparison uses matching filters and identical held-out rows.
if nargin < 1 || isempty(outDir)
    outDir = fullfile(pwd, ['SpikeScout_comparison_' datestr(now,'yyyymmdd_HHMMSS')]);
end
if nargin < 2, runLive = false; end
if nargin < 3, full5to50Model = ''; end
assert(islogical(runLive) && isscalar(runLive), 'runLive must be true or false.');
root = '/data/MEG/Research/SpikeDetection/DL_model';
Inventory = model_inventory(root, full5to50Model);
Shared = reported_candidates();
Other = other_benchmarks();
if runLive
    [Shared, Inventory] = refresh_candidates(Shared, Inventory, root);
end

if ~isfolder(outDir)
    [ok, message] = mkdir(outDir);
    assert(ok,'Could not create the comparison folder: %s',message);
end
outputs = {'model_inventory.csv','shared_candidate_results.csv', ...
    'other_benchmark_results.csv','shared_candidate_test.png'};
assert(~any(isfile(fullfile(string(outDir),string(outputs)))), ...
    'Choose a fresh output folder to preserve previous results.');
writetable(Inventory, fullfile(outDir,outputs{1}));
writetable(Shared, fullfile(outDir,outputs{2}));
writetable(Other, fullfile(outDir,outputs{3}));
make_test_figure(Shared(Shared.Split=="test",:), fullfile(outDir,outputs{4}));
fprintf('\nShared detector-candidate test results\n');
disp(Shared(Shared.Split=="test", ...
    {'Model','AP','RecallPct','SpikesCaught','RejectedFlagged','PrecisionPct','Evidence'}));
fprintf('Tables and figure saved in %s\n',outDir);
end

function T = model_inventory(root, full5to50Model)
keys = ["legacy_manoj";"manoj_c";"combined_c0";"combined_5_50"; ...
    "combined_5_50_aug";"combined_aug";"background";"full";"full_aug";"full_5_50"];
labels = ["Manoj only";"Manoj only C";"Manoj + Clinical"; ...
    "Manoj + Clinical, paired";"Manoj + Clinical";"Manoj + Clinical"; ...
    "Manoj vs. sampled background";"Manoj + Clinical + background"; ...
    "Manoj + Clinical + background";"Manoj + Clinical + background, paired"];
band = ["5-50";"1-70";"1-70";"5-50";"5-50";"1-70";"1-70";"1-70";"1-70";"5-50"];
lineNoise = ["Legacy preprocessing";"59-61 Hz notch";"59-61 Hz notch"; ...
    "Notch-labeled dataset";"Unreported";"59-61 Hz notch";"59-61 Hz notch"; ...
    "59-61 Hz notch";"59-61 Hz notch";"Off"];
augmentation = ["None";"None";"None";"None";"Polarity";"Polarity"; ...
    "None";"None";"Polarity";"None planned"];
nTrain = [4968;5370;9079;9079;NaN;9079;2082;10934;10934;10934];
trainSubjects = [41;44;93;93;NaN;93;40;93;93;93];
valSubjects = [9;9;9;9;NaN;9;9;9;9;9];
testSubjects = valSubjects;
epoch = [5;0;0;1;NaN;4;1;5;NaN;NaN];
valAcc = [72.48;NaN;NaN;68.00;NaN;NaN;74.31;72.72;NaN;NaN];
testAcc = [62.77;NaN;NaN;60.82;NaN;NaN;79.20;67.59;NaN;NaN];
status = ["Reported trained checkpoint"; ...
    "Initialization saved as epoch 0";"Initialization saved as epoch 0"; ...
    "Reported trained checkpoint";"Model file listed; metrics unreported"; ...
    "Candidate and balanced-background benchmarks completed";"Shared candidate benchmark completed"; ...
    "Shared candidate benchmark completed"; ...
    "Best shown epoch 3 through epoch 7: val accuracy 70.85%, loss 0.6327"; ...
    "Build in progress; counts are planned"];
fileNames = [""; ...
    "Step13o_Manoj_RunTypeRobust_bp1_70_notch59_61_20261102_211235.mat"; ...
    "Step13o_ManojPlusClinical_bp1_70_noAug_20261103_184705.mat"; ...
    "Step13o_ManojPlusClinical_bp5_50_noAug_20261104_095229.mat"; ...
    "Step13o_ManojPlusClinical_bp5_50_Aug_20261104_103022.mat"; ...
    "Step13o_ManojPlusClinical_bp1_70_Aug_20261104_100648.mat"; ...
    "Step13o_ManojSpikeVsBackground_bp1_70_noAug_20261104_171435.mat"; ...
    "Step13o_ManojPlusClinicalBackground_bp1_70_noAug_20261105_135809.mat"; ...
    "Step13o_ManojPlusClinicalBackground_bp1_70_Aug_20261105_130621.mat";""];
modelFiles = strings(size(fileNames));
present = strlength(fileNames)>0;
modelFiles(present) = fullfile(root,'model_outputs_normalizationC',fileNames(present));
modelFiles(end) = string(full5to50Model);
liveEligible = [false;false;false;true;true;true;true;true;true;true];
T = table(keys,labels,band,lineNoise,augmentation,nTrain,trainSubjects,valSubjects, ...
    testSubjects,epoch,valAcc,testAcc,status,modelFiles,liveEligible, ...
    'VariableNames',{'Key','Model','BandHz','LineNoise','Augmentation','TrainingEpochs', ...
    'TrainSubjects','ValidationSubjects','TestSubjects','SelectedEpoch','ValAccuracyPct', ...
    'TestAccuracyPct','Status','ModelFile','LiveEligible'});
end

function T = reported_candidates()
key = ["background";"background";"full";"full";"combined_aug";"combined_aug"];
model = ["Manoj vs. sampled background";"Manoj vs. sampled background"; ...
    "Full, no augmentation";"Full, no augmentation"; ...
    "Manoj + Clinical, polarity";"Manoj + Clinical, polarity"];
split = ["val";"test";"val";"test";"val";"test"];
epoch = [1;1;5;5;4;4];
AP = [0.25356;0.41287;0.36508;0.59509;0.32226;0.63214];
cutoff = [0.22861;0.22861;0.037927791476249695;0.037927791476249695;0.054128;0.054128];
TP = [261;395;261;364;261;411];
spikes = [290;435;290;435;290;435];
FP = [867;628;551;419;603;450];
rejected = [938;716;938;716;938;716];
T = result_table(key,model,repmat("1-70",6,1),epoch,split,AP,cutoff,TP,spikes,FP,rejected, ...
    repmat("Reported",6,1));
end

function T = result_table(key,model,band,epoch,split,AP,cutoff,TP,spikes,FP,rejected,evidence)
T = table(key,model,band,epoch,split,AP,cutoff,TP,spikes,100*TP./spikes,FP,rejected, ...
    100*FP./rejected,100*TP./(TP+FP),TP+FP,evidence, ...
    'VariableNames',{'Key','Model','BandHz','Epoch','Split','AP','Cutoff', ...
    'SpikesCaught','Spikes','RecallPct','RejectedFlagged','Rejected', ...
    'RejectedFlaggedPct','PrecisionPct','TotalFlagged','Evidence'});
end

function T = other_benchmarks()
benchmark = ["Balanced spike/background"; ...
    "Legacy Manoj 5-50 candidate validation";"Legacy Manoj 5-50 candidate validation"; ...
    "Grouped candidate validation";"Grouped candidate validation"; ...
    "Paired 5-50 candidate validation";repmat("Older reviewer-8 spike/background test",5,1)];
model = ["Manoj vs. sampled background";"Manoj CNN";"AutoSpike features"; ...
    "AutoSpike features";"AutoSpike + CNN";"Manoj + Clinical CNN"; ...
    "W-CNN";"W-CNN + features";"R-CNN";"R-CNN + features";"Features"];
split = ["test";repmat("val",5,1);repmat("test",5,1)];
n = [870;1130;1130;1130;1130;1228;repmat(2462,5,1)];
AP = [0.889;nan(5,1);0.80;0.85;0.78;0.83;0.85];
PRAUC = [0.886;0.403;0.531;0.466;0.469;0.319;nan(5,1)];
AUROC = [0.860;nan(5,1);0.83;0.88;0.80;0.85;0.86];
recall = [90.8;90.0;90.3;90.7;90.0;90.0;nan(5,1)];
precision = [60.3;35.1;37.1;32.3;35.0;30.5;nan(5,1)];
T = table(benchmark,model,split,n,AP,PRAUC,AUROC,recall,precision, ...
    'VariableNames',{'Benchmark','Model','Split','Epochs','AP','PRAUC','AUROC', ...
    'RecallPct','PrecisionPct'});
end

function [Shared, Inventory] = refresh_candidates(Shared, Inventory, root)
assert(exist('Step14f_Compare_CNNs_On_Reviewer_CandidatesC','file')==2, ...
    'Add Step14f_Compare_CNNs_On_Reviewer_CandidatesC to the MATLAB path.');
anchor = fullfile(root,'dataset_ManojPlusClinical_bp1_70_withBackground_20261104_112710.mat');
assert(isfile(anchor), 'Shared candidate dataset not found: %s',anchor);
keys = {'event_uid_val','event_uid_test','y_val','y_test','subject_id_val','subject_id_test'};
reference = load(anchor,keys{:});
for k = find(Inventory.LiveEligible).'
    file = Inventory.ModelFile(k);
    if strlength(file)==0 || ~isfile(file)
        fprintf('Using reported results or pending status for %s. Model file unavailable.\n', ...
            Inventory.Key(k));
        continue;
    end
    try
        M = load(file,'bestEpoch','opts','spikeScoutMeta');
        if M.bestEpoch < 1
            fprintf('Skipping initialization checkpoint: %s\n',file);
            continue;
        end
        spec = M.spikeScoutMeta.preprocessSpec;
        band = spec.bpFreq;
        if Inventory.Key(k)=="full_5_50"
            assert(isequal(band,[5 50]) && strcmp(spec.lineNoiseMethod,'none') && ...
                isfield(M.opts,'usePolarityAugmentation') && ~M.opts.usePolarityAugmentation, ...
                'The full paired model must use 5-50 Hz, no notch, and no augmentation.');
        end
        evaluationFile = anchor;
        if ~isequal(band,[1 70])
            evaluationFile = M.opts.reviewerDatasetFile;
            assert(isfile(evaluationFile), 'Paired candidate file not found: %s',evaluationFile);
            pairKeys = keys;
            pairReference = reference;
            if Inventory.Key(k)=="full_5_50"
                pairKeys = [keys {'event_uid_train','y_train','subject_id_train'}];
                pairReference = load(anchor,pairKeys{:});
            end
            paired = load(evaluationFile,pairKeys{:});
            for j = 1:numel(pairKeys)
                field = pairKeys{j};
                assert(isequaln(paired.(field),pairReference.(field)), ...
                    'Paired candidate rows differ in %s for %s.',field,file);
            end
        end
        T = Step14f_Compare_CNNs_On_Reviewer_CandidatesC(file,evaluationFile,0.90);
        key = Inventory.Key(k);
        name = Inventory.Model(k);
        % Keep the snapshot names for the three already reported comparisons.
        existing = find(Shared.Key==key,1);
        if ~isempty(existing), name = Shared.Model(existing); end
        n = height(T);
        updated = result_table(repmat(key,n,1),repmat(name,n,1), ...
            repmat(string(sprintf('%g-%g',band(1),band(2))),n,1), ...
            T.Epoch,T.Split,T.AP,T.Cutoff,T.SpikesCaught,T.Spikes, ...
            T.RejectedFlagged,T.Rejected,repmat("Rescored",n,1));
        Shared = [Shared(Shared.Key~=key,:);updated];
        Inventory.SelectedEpoch(k) = M.bestEpoch;
        Inventory.Status(k) = "Shared candidate benchmark rescored";
    catch err
        Inventory.Status(k) = Inventory.Status(k) + " | Refresh skipped: " + string(err.message);
        warning('SpikeScoutMeeting:RefreshSkipped', ...
            'Keeping reported results or pending status for %s. %s',Inventory.Key(k),err.message);
    end
end
end

function make_test_figure(T, outFile)
assert(~isempty(T),'No shared candidate test results to plot.');
n = height(T);
labels = T.Model;
% Short labels keep the shared test chart readable on a meeting slide.
labels(T.Key=="background") = "Manoj vs BG";
labels(T.Key=="full") = "Full, no aug";
labels(T.Key=="combined_aug") = "Manoj + Clinical, aug";
labels(T.Key=="full_aug") = "Full, aug";
labels(T.Key=="full_5_50") = "Full 5-50, no aug";
labels(T.Key=="combined_5_50") = "Clinical 5-50, no aug";
labels(T.Key=="combined_5_50_aug") = "Clinical 5-50, aug";
fig = figure('Color','w','Visible','off','Units','pixels','Position',[50 50 1500 700]);
closeFigure = onCleanup(@() close(fig));
colors = [0.19 0.42 0.64; 0.15 0.56 0.47; 0.88 0.52 0.19];
subplot(1,3,1)
bar(T.AP,0.68,'FaceColor',colors(1,:));
hold on
baseline = T.Spikes(1)/(T.Spikes(1)+T.Rejected(1));
plot([0.5 n+0.5],[baseline baseline],'--','Color',[0.4 0.4 0.4],'LineWidth',1.2);
ylim([0 1]); xlim([0.5 n+0.5]);
ylabel('Average precision');
title('A  Test ranking');
for k = 1:n
    text(k,T.AP(k)+0.025,sprintf('%.2f',T.AP(k)),'HorizontalAlignment','center');
end
legend({'AP',sprintf('Spike prevalence %.2f',baseline)},'Location','northwest','Box','off');
style_axes(labels)

subplot(1,3,2)
bar(T.RecallPct,0.68,'FaceColor',colors(2,:));
ylim([0 110]); xlim([0.5 n+0.5]);
ylabel('Spikes caught (%)');
title('B  Test recall');
for k = 1:n
    text(k,T.RecallPct(k)+2,sprintf('%d/%d',T.SpikesCaught(k),T.Spikes(k)), ...
        'HorizontalAlignment','center');
end
style_axes(labels)

subplot(1,3,3)
b = bar([T.SpikesCaught T.RejectedFlagged],0.68,'stacked');
b(1).FaceColor = colors(2,:);
b(2).FaceColor = colors(3,:);
ylim([0 max(T.TotalFlagged)*1.20]); xlim([0.5 n+0.5]);
ylabel('Candidate windows flagged');
title('C  Review workload');
for k = 1:n
    text(k,T.TotalFlagged(k)+20,sprintf('%d',T.TotalFlagged(k)), ...
        'HorizontalAlignment','center');
end
legend({'Marked spikes','Unmatched candidates'},'Location','northoutside','Box','off');
style_axes(labels)
sgtitle({'SpikeScout | Shared detector-candidate test', ...
    '435 marked spikes + 716 unmatched candidates | Cutoffs chosen on validation at 90% recall'}, ...
    'FontSize',16,'FontWeight','bold');
set(fig,'PaperPositionMode','auto');
print(fig,outFile,'-dpng','-r180');
end

function style_axes(labels)
set(gca,'XTick',1:numel(labels),'XTickLabel',cellstr(labels), ...
    'XTickLabelRotation',30,'FontSize',11,'TickDir','out','Box','off');
grid on
set(gca,'XGrid','off','GridAlpha',0.18);
end

