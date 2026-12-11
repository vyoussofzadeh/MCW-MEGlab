function Q = Step0j_Review_Clinical_Onset_QA_C(reviewFile, revisitDeferred)
% Review generated onset PNGs and save explicit decisions in the reviewed CSV.
% Pass true as the second argument to revisit deferred rows.
if nargin < 2, revisitDeferred = false; end
validateattributes(revisitDeferred,{'logical'},{'scalar'});
assert(isfile(reviewFile),'Pass the copied onset_QA_review_queue_reviewed.csv.');
columns = {'event_uid','subject','plot_file','label_reviewed','timing_alignment_reviewed'};
readOpts = detectImportOptions(reviewFile,'TextType','string');
assert(all(ismember(columns,readOpts.VariableNames)),'Expected the Step0c onset review columns.');
textFields = intersect([columns,{'review_decision'}],readOpts.VariableNames,'stable');
readOpts = setvartype(readOpts,textFields,'string');
Q = readtable(reviewFile,readOpts);
assert(all(~ismissing(Q.event_uid) & strlength(Q.event_uid)>0) && ...
    numel(unique(Q.event_uid))==height(Q),'Expected one unique event UID per review row.');
if ~ismember('review_decision',Q.Properties.VariableNames)
    Q.review_decision = strings(height(Q),1);
end
Q.review_decision(ismissing(Q.review_decision)) = "";
approved = yes(Q.label_reviewed) & yes(Q.timing_alignment_reviewed);
pending = find(~approved & (revisitDeferred | Q.review_decision~="deferred"));
if isempty(pending)
    fprintf('No pending plots. %d/%d events approved.\n',nnz(approved),height(Q));
    return;
end

fig = figure('Name','Clinical spike onset review','NumberTitle','off', ...
    'Units','normalized','OuterPosition',[0.05 0.03 0.90 0.94], ...
    'CloseRequestFcn',@(source,~) decide(source,"stop"));
closeReview = onCleanup(@() delete(fig)); %#ok<NASGU>
ax = axes('Parent',fig,'Units','normalized','Position',[0.03 0.105 0.94 0.84]);
header = uicontrol(fig,'Style','text','Units','normalized','Position',[0.03 0.95 0.94 0.03]);
labels = {'Approve spike and timing','Defer','Stop'};
choices = ["approve","defer","stop"];
for k = 1:numel(labels)
    choice = choices(k);
    uicontrol(fig,'Style','pushbutton','String',labels{k},'Units','normalized', ...
        'Position',[0.17+0.23*(k-1) 0.027 0.20 0.052], ...
        'Callback',@(~,~) decide(fig,choice));
end

lastSaved = fileread(reviewFile);
[parent,~,~] = fileparts(char(reviewFile));
if isempty(parent), parent = pwd; end
for i = pending.'
    plotFile = Q.plot_file(i);
    if ismissing(plotFile) || ~isfile(plotFile)
        warning('ClinicalOnsetQA:MissingPlot','Missing plot for event %s.',char(Q.event_uid(i)));
        continue;
    end
    [pixels,map] = imread(plotFile);
    image(ax,pixels);
    if ~isempty(map), colormap(ax,map); end
    axis(ax,'image');
    axis(ax,'off');
    header.String = sprintf('Row %d/%d    %s    %d approved', ...
        i,height(Q),char(Q.subject(i)),nnz(approved));
    setappdata(fig,'Decision',"");
    uiwait(fig);
    choice = getappdata(fig,'Decision');
    if choice=="stop" || choice=="", break; end
    if choice=="approve"
        Q.label_reviewed(i) = "yes";
        Q.timing_alignment_reviewed(i) = "yes";
        Q.review_decision(i) = "approved";
        approved(i) = true;
    else
        Q.review_decision(i) = "deferred";
    end
    assert(strcmp(lastSaved,fileread(reviewFile)), ...
        'The review CSV changed in another program. Reopen it to continue.');
    staged = [tempname(parent) '.csv'];
    deleteStaged = onCleanup(@() delete_if_present(staged));
    writetable(Q,staged);
    [ok,message] = movefile(staged,reviewFile,'f');
    assert(ok,'Could not save review decisions: %s',message);
    clear deleteStaged
    lastSaved = fileread(reviewFile);
end
fprintf('%d/%d events approved. Decisions saved to %s\n',nnz(approved),height(Q),char(reviewFile));
end

function decide(fig,choice)
setappdata(fig,'Decision',choice);
uiresume(fig);
end

function result = yes(value)
result = ismember(lower(strtrim(string(value))),["yes","true","1"]);
end

function delete_if_present(file)
if isfile(file), delete(file); end
end
