function [Metrics, fig, outFile] = Step14h_Plot_Grouped_CV_C(root, outFile)
% Plot paired ROC, precision-recall and review workload from saved CV scores.
% Run on Squiggles. No retraining or waveform files are needed.
% [Metrics, fig, outFile] = Step14h_Plot_Grouped_CV_C;
if nargin < 1 || isempty(root)
    root = '/data/MEG/Research/SpikeDetection/DL_model';
end
if nargin < 2 || isempty(outFile)
    outFile = fullfile(pwd,['SpikeScout_Grouped_CV_' datestr(now,'yyyymmdd_HHMMSS') '.png']);
end
outFile = char(outFile);
[outFolder,~,ext] = fileparts(outFile);
assert(strcmpi(ext,'.png') && (isempty(outFolder) || isfolder(outFolder)), ...
    'Specify a PNG in an existing output folder.');
assert(~isfile(outFile),'Choose a new figure output path.');

armNames = ["Manoj only","Manoj + Clinical"];
armDirs = ["cv_ManojOnly_bp1_70_polarity","cv_ManojPlusClinical_bp1_70_polarity"];
colors = [0.00 0.45 0.70; 0.84 0.37 0.00];
K = 5;
axisGrid = linspace(0,1,301)';
curves = cell(K,2);
meanROC = zeros(numel(axisGrid),2);
meanPR = zeros(numel(axisGrid),2);
AP = zeros(K,2);
AUROC = zeros(K,2);
caught = zeros(K,2);
unmatchedFlagged = zeros(K,2);
nSpikes = zeros(K,1);
nUnmatched = zeros(K,1);
allUID = strings(0,1);
allSubjects = strings(0,1);
for f = 1:K
    E = cell(2,1);
    for a = 1:2
        file = fullfile(root,armDirs(a),sprintf('fold_%02d',f),'results.mat');
        E{a} = read_outer_scores(file,f);
    end
    uid = string(E{1}.EventUID(:));
    subjects = unique(subject_key(E{1}.Subject));
    y = double(E{1}.Label(:));
    assert(isequal(uid,string(E{2}.EventUID(:))) && ...
        isequal(double(E{2}.Label(:)),y) && ...
        isequal(subject_key(E{1}.Subject),subject_key(E{2}.Subject)), ...
        'The two arms have different outer evaluation rows in fold %d.',f);
    assert(numel(unique(uid))==numel(uid) && isempty(intersect(allUID,uid)) && ...
        isempty(intersect(allSubjects,subjects)), ...
        'Outer evaluation rows or patients occur in multiple folds.');
    allUID = [allUID;uid];
    allSubjects = [allSubjects;subjects];
    nSpikes(f) = nnz(y==1);
    nUnmatched(f) = nnz(y==0);
    for a = 1:2
        P = make_curve(y,E{a}.SpikeScore);
        curves{f,a} = P;
        AP(f,a) = P.AP;
        AUROC(f,a) = P.AUROC;
        meanROC(:,a) = meanROC(:,a) + roc_at_grid(P,axisGrid)/K;
        meanPR(:,a) = meanPR(:,a) + ...
            arrayfun(@(r) P.PRPrecision(find(P.PRRecall>=r,1)),axisGrid)/K;
        flagged = logical(E{a}.Flagged(:));
        caught(f,a) = nnz(flagged & y==1);
        unmatchedFlagged(f,a) = nnz(flagged & y==0);
    end
end
recall = 100*caught./nSpikes;
precision = 100*caught./(caught+unmatchedFlagged);
Metrics = table((1:K)',AP(:,1),AP(:,2),AP(:,2)-AP(:,1),AUROC(:,1),AUROC(:,2), ...
    recall(:,1),recall(:,2),precision(:,1),precision(:,2), ...
    'VariableNames',{'Fold','ManojOnlyAP','ManojClinicalAP','DeltaAP', ...
    'ManojOnlyAUROC','ManojClinicalAUROC','ManojOnlyRecallPct','ManojClinicalRecallPct', ...
    'ManojOnlyPrecisionPct','ManojClinicalPrecisionPct'});

fig = figure('Color','w','Position',[80 70 1350 820]);
rocAx = subplot(2,2,1,'Parent',fig);
prAx = subplot(2,2,2,'Parent',fig);
hold(rocAx,'on')
hold(prAx,'on')
chanceROC = plot(rocAx,[0 1],[0 1],'--','Color',[0.5 0.5 0.5]);
prevalence = mean(nSpikes./(nSpikes+nUnmatched));
chancePR = plot(prAx,[0 1],[prevalence prevalence],'--','Color',[0.5 0.5 0.5]);
rocLines = gobjects(2,1);
prLines = gobjects(2,1);
for a = 1:2
    pale = 0.75 + 0.25*colors(a,:);
    for f = 1:K
        P = curves{f,a};
        plot(rocAx,P.FPR,P.Recall,'Color',pale);
        x = reshape([P.PRRecallLeft P.PRRecall].',[],1);
        plot(prAx,x,repelem(P.PRPrecision,2),'Color',pale);
    end
    rocLines(a) = plot(rocAx,[0;axisGrid],[0;meanROC(:,a)], ...
        'Color',colors(a,:),'LineWidth',2.5);
    prLines(a) = plot(prAx,axisGrid,meanPR(:,a),'Color',colors(a,:),'LineWidth',2.5);
end
legend(rocAx,[rocLines;chanceROC], ...
    [armNames(:) + compose("  |  AUROC %.3f",mean(AUROC,1)');"Chance"], ...
    'Location','southeast','Box','off');
legend(prAx,[prLines;chancePR], ...
    [armNames(:) + compose("  |  AP %.3f",mean(AP,1)'); ...
    string(sprintf('Mean fold prevalence %.3f',prevalence))], ...
    'Location','northeast','Box','off');
title(rocAx,'A  ROC by held-out fold')
xlabel(rocAx,'False-positive rate')
ylabel(rocAx,'Recall')
title(prAx,'B  Precision-recall by held-out fold')
xlabel(prAx,'Recall')
ylabel(prAx,'Precision')
xlim(rocAx,[0 1]); ylim(rocAx,[0 1]);
xlim(prAx,[0 1]); ylim(prAx,[0 1]);
grid(rocAx,'on')
grid(prAx,'on')

apAx = subplot(2,2,3,'Parent',fig);
hold(apAx,'on')
for f = 1:K
    plot(apAx,AP(f,:),[f f],'-','Color',[0.75 0.75 0.75],'LineWidth',1.5);
end
dots = gobjects(2,1);
for a = 1:2
    dots(a) = scatter(apAx,AP(:,a),1:K,52,colors(a,:),'filled');
end
legend(apAx,dots,armNames,'Location','southeast','Box','off');
set(apAx,'YDir','reverse','YTick',1:K,'YLim',[0.5 K+0.5]);
xlim(apAx,[0 1])
xlabel(apAx,'Average precision')
ylabel(apAx,'Held-out fold')
title(apAx,'C  Paired average precision')
grid(apAx,'on')

workAx = subplot(2,2,4,'Parent',fig);
trueFlags = sum(caught,1)';
otherFlags = sum(unmatchedFlagged,1)';
totalFlags = trueFlags + otherFlags;
bars = barh(workAx,[trueFlags otherFlags],0.55,'stacked');
bars(1).FaceColor = [0.14 0.56 0.46];
bars(2).FaceColor = [0.74 0.77 0.80];
set(workAx,'YTick',1:2,'YTickLabel',armNames,'YDir','reverse');
xlim(workAx,[0 1.32*max(totalFlags)])
for a = 1:2
    text(workAx,totalFlags(a)+60,a,sprintf('%d flagged | %.1f%% recall', ...
        totalFlags(a),100*trueFlags(a)/sum(nSpikes)),'FontSize',9);
end
legend(workAx,bars,{'Marked spikes caught','Unmatched flagged'}, ...
    'Location','southoutside','Orientation','horizontal','Box','off');
xlabel(workAx,'Flagged windows')
title(workAx,'D  Workload at validation-selected cutoffs')
set([rocAx prAx apAx workAx],'FontSize',11,'Box','off','TickDir','out');
sgtitle(fig,{'SpikeScout | Five-fold patient-grouped assessment', ...
    sprintf('%d patients | %d held-out windows | Bold lines show the mean across folds', ...
    numel(allSubjects),numel(allUID))},'FontWeight','bold');
set(fig,'PaperPositionMode','auto');
print(fig,outFile,'-dpng','-r200')
disp(Metrics)
fprintf('Figure saved to %s\n',outFile);
end

function E = read_outer_scores(file,fold)
assert(isfile(file),'Missing scored fold: %s',file);
S = load(file,'Scores');
assert(isfield(S,'Scores') && all(ismember( ...
    {'Split','EventUID','Subject','Label','SpikeScore','Flagged','Fold'}, ...
    S.Scores.Properties.VariableNames)), 'Unexpected score table in %s.',file);
E = S.Scores(string(S.Scores.Split)=="test",:);
E = sortrows(E,'EventUID');
y = double(E.Label(:));
p = double(E.SpikeScore(:));
assert(~isempty(E) && all(E.Fold==fold) && all(ismember(y,[0 1])) && ...
    any(y==1) && any(y==0) && all(isfinite(p) & p>=0 & p<=1) && ...
    all(ismember(E.Flagged,[0 1])), 'Invalid outer-fold scores in %s.',file);
end

function P = make_curve(y,p)
[score,order] = sort(double(p(:)),'descend');
ends = [find(diff(score)~=0);numel(score)];
cumulativeTP = cumsum(y(order)==1);
tp = cumulativeTP(ends);
P.Recall = [0;tp/nnz(y==1)];
P.FPR = [0;(ends-tp)/nnz(y==0)];
precision = tp./ends;
gain = diff(P.Recall);
P.AP = sum(gain.*precision);
P.AUROC = trapz(P.FPR,P.Recall);
increases = gain>0;
P.PRRecall = P.Recall(find(increases)+1);
P.PRRecallLeft = [0;P.PRRecall(1:end-1)];
P.PRPrecision = precision(increases);
end

function tpr = roc_at_grid(P,x)
% Preserve vertical ROC segments when interpolating between distinct FPRs.
[fpr,first] = unique(P.FPR,'first');
[~,last] = unique(P.FPR,'last');
left = discretize(x,[fpr;Inf]);
right = min(left+1,numel(fpr));
weight = (x-fpr(left))./max(fpr(right)-fpr(left),eps);
tpr = P.Recall(last(left)) + weight.*(P.Recall(first(right))-P.Recall(last(left)));
end

function key = subject_key(x)
key = regexprep(lower(strtrim(string(x(:)))),'_run_?\d+.*$','');
key = regexprep(key,'[^a-z0-9]','');
assert(all(~ismissing(key) & strlength(key)>0),'Missing subject ID.');
end

