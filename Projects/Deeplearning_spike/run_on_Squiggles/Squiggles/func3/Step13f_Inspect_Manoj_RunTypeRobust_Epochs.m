function viewer = Step13f_Inspect_Manoj_RunTypeRobust_Epochs(optsIn)
% Read-only viewer for normalized 1-70 Hz Manoj epochs, one epoch at a time.
% Options: datasetFile, split ('train' or 'val'), nChannels, timeWindowMs,
% traceGain, rngSeed. Zero is the saved epoch center.

if nargin<1 || isempty(optsIn), optsIn = struct(); end
defaultFile = ['/data/MEG/Research/SpikeDetection/DL_model/' ...
    'dataset_Manoj_RunTypeRobust_bp1_70_notch59_61_20261102_183035.mat'];
opts = struct('datasetFile',defaultFile,'split','train','nChannels',8,'rngSeed',20261029, ...
    'timeWindowMs',[-150 150],'traceGain',1);
fields = fieldnames(optsIn);
for ii = 1:numel(fields), opts.(fields{ii}) = optsIn.(fields{ii}); end
assert(isfile(opts.datasetFile),'Dataset not found:\n%s',opts.datasetFile);
assert(isscalar(opts.nChannels) && isfinite(opts.nChannels) && opts.nChannels>=1 && ...
    opts.nChannels==floor(opts.nChannels),'nChannels must be a positive integer.');
assert(isnumeric(opts.timeWindowMs) && numel(opts.timeWindowMs)==2 && ...
    all(isfinite(opts.timeWindowMs(:))) && diff(opts.timeWindowMs(:))>0, ...
    'timeWindowMs must contain two increasing finite times in milliseconds.');
assert(isscalar(opts.traceGain) && isfinite(opts.traceGain) && opts.traceGain>0, ...
    'traceGain must be a positive finite number.');

splitName = string(opts.split);
assert(isscalar(splitName) && any(splitName == ["train","val"]), ...
    'Choose split train or val.');
xVar = char("X_" + splitName);
yVar = char("y_" + splitName);
subjectVar = char("subject_id_" + splitName);
baseVar = char("base_" + splitName);
S = load(opts.datasetFile, yVar, subjectVar, baseVar, 'chanLabels', 'FsModel', 'tsec');
required = {yVar, subjectVar, baseVar, 'chanLabels', 'FsModel', 'tsec'};
assert(all(isfield(S,required)), 'Expected RunTypeRobust dataset metadata.');
m = matfile(opts.datasetFile);
dimensions = size(m,xVar);
assert(numel(dimensions)==3 && dimensions(2)==306 && dimensions(3)==151 && ...
    isequal(double(S.FsModel),200), 'Expected 306 channels, 151 samples, 200 Hz.');
nEpoch = dimensions(1); C = dimensions(2); T = dimensions(3);
y = double(S.(yVar)(:));
subjects = string(S.(subjectVar)(:));
bases = string(S.(baseVar)(:));
labels = string(S.chanLabels(:));
assert(numel(y)==nEpoch && numel(subjects)==nEpoch && numel(bases)==nEpoch && ...
    numel(labels)==C, 'Epoch metadata lengths differ from the selected array.');
assert(all(ismember(y,[0 1])), 'Expected binary Manoj labels.');
normalizedLabels = upper(regexprep(labels,'\s+',''));
assert(numel(unique(normalizedLabels))==C && ...
    all(~cellfun(@isempty,regexp(cellstr(normalizedLabels),'^MEG[0-9]{4}$','once'))), ...
    'Expected unique Neuromag MEG channel labels.');
magChannels = find(endsWith(normalizedLabels,'1'));
gradChannels = find(endsWith(normalizedLabels,'2') | endsWith(normalizedLabels,'3'));
assert(numel(magChannels)==102 && numel(gradChannels)==204,'Unexpected Neuromag channel types.');

groupNames = {'Manoj marked spikes','Manoj rejected candidates'};
groups = {find(y==1),find(y==0)};
for gg = 1:numel(groups)
    assert(~isempty(groups{gg}),'Training group is empty: %s',groupNames{gg});
    groups{gg} = patient_round_robin(groups{gg},subjects);
    fprintf('%s: %d epochs from %d patients.\n',groupNames{gg}, ...
        numel(groups{gg}),numel(unique(subjects(groups{gg}))));
end
stream = RandStream('mt19937ar','Seed',double(opts.rngSeed));
currentGroup = 1; position = 1;
timeMs = 1000*double(S.tsec(:)');
assert(isequal(size(timeMs),[1,T]) && all(abs(timeMs-5*(-50:100))<1e-6), ...
    'Unexpected time axis for the saved epochs.');
opts.timeWindowMs = double(opts.timeWindowMs(:)');
assert(opts.timeWindowMs(1)>=timeMs(1) && opts.timeWindowMs(2)<=timeMs(end), ...
    'timeWindowMs must lie inside the saved -250 to +500 ms epoch.');
assert(sum(timeMs>=opts.timeWindowMs(1) & timeMs<=opts.timeWindowMs(2))>=2, ...
    'Choose a window containing at least two saved samples (5 ms apart).');
fig = figure('Name','Manoj 1-70 Hz epoch inspection','NumberTitle','off', ...
    'Color','w','Position',[80 70 1380 850]);
axTraces = axes('Parent',fig,'Position',[0.09 0.39 0.65 0.51]);
axRms = axes('Parent',fig,'Position',[0.09 0.10 0.65 0.19]);
uicontrol(fig,'Style','text','Units','normalized','Position',[0.78 0.90 0.20 0.04], ...
    'String','Manoj label','BackgroundColor','w','HorizontalAlignment','left');
groupMenu = uicontrol(fig,'Style','popupmenu','Units','normalized', ...
    'Position',[0.78 0.85 0.20 0.05],'String',groupNames,'Callback',@change_group);
uicontrol(fig,'Style','text','Units','normalized','Position',[0.78 0.79 0.20 0.04], ...
    'String','Sensor type','BackgroundColor','w','HorizontalAlignment','left');
sensorMenu = uicontrol(fig,'Style','popupmenu','Units','normalized', ...
    'Position',[0.78 0.74 0.20 0.05], ...
    'String',{'Magnetometers','Gradiometers','All MEG'},'Callback',@change_sensors);
uicontrol(fig,'Style','text','Units','normalized','Position',[0.78 0.69 0.20 0.035], ...
    'String','Time window (ms): start / end','BackgroundColor','w','HorizontalAlignment','left');
windowStart = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.78 0.65 0.095 0.04], ...
    'String',num2str(opts.timeWindowMs(1)),'Callback',@change_window);
windowEnd = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.885 0.65 0.095 0.04], ...
    'String',num2str(opts.timeWindowMs(2)),'Callback',@change_window);
uicontrol(fig,'Style','text','Units','normalized','Position',[0.78 0.60 0.095 0.035], ...
    'String','Channels','BackgroundColor','w','HorizontalAlignment','left');
uicontrol(fig,'Style','text','Units','normalized','Position',[0.885 0.60 0.095 0.035], ...
    'String','Trace gain','BackgroundColor','w','HorizontalAlignment','left');
channelEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.78 0.56 0.095 0.04], ...
    'String',num2str(opts.nChannels),'Callback',@change_channel_count);
gainEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.885 0.56 0.095 0.04], ...
    'String',num2str(opts.traceGain),'Callback',@change_gain);
uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.78 0.49 0.095 0.05], ...
    'String','Previous','Callback',@previous_epoch);
uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.885 0.49 0.095 0.05], ...
    'String','Next','Callback',@next_epoch);
uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.78 0.425 0.20 0.05], ...
    'String','Random patient / epoch','Callback',@random_epoch);
infoText = uicontrol(fig,'Style','text','Units','normalized','Position',[0.78 0.015 0.20 0.395], ...
    'BackgroundColor','w','HorizontalAlignment','left','FontSize',9);
viewer = struct('figure',fig,'datasetFile',opts.datasetFile,'groupNames',{groupNames}, ...
    'groupCounts',cellfun(@numel,groups),'split',splitName, ...
    'axesTraces',axTraces,'axesRms',axRms,'setTimeWindow',@set_time_window);
draw_epoch;
fprintf('Viewer is read-only. Previous/Next cycle across patients; Random samples a patient, then an epoch.\n');

    function change_group(~,~)
        currentGroup = get(groupMenu,'Value'); position = 1; draw_epoch;
    end

    function change_sensors(~,~)
        draw_epoch;
    end

    function change_window(~,~)
        limits = [str2double(get(windowStart,'String')) str2double(get(windowEnd,'String'))];
        valid = all(isfinite(limits)) && limits(1)<limits(2) && ...
            limits(1)>=timeMs(1) && limits(2)<=timeMs(end) && ...
            sum(timeMs>=limits(1) & timeMs<=limits(2))>=2;
        if ~valid
            set(windowStart,'String',num2str(opts.timeWindowMs(1)));
            set(windowEnd,'String',num2str(opts.timeWindowMs(2)));
            errordlg('Enter increasing times within -250 to +500 ms, with at least two samples.', ...
                'Invalid time window','modal');
            return;
        end
        opts.timeWindowMs = limits;
        draw_epoch;
    end

    function set_time_window(limits)
        assert(isnumeric(limits) && numel(limits)==2 && all(isfinite(limits(:))) && ...
            limits(1)<limits(2) && limits(1)>=timeMs(1) && limits(2)<=timeMs(end) && ...
            sum(timeMs>=limits(1) & timeMs<=limits(2))>=2, ...
            'Use increasing times within -250 to +500 ms, containing at least two samples.');
        opts.timeWindowMs = double(limits(:)');
        set(windowStart,'String',num2str(opts.timeWindowMs(1)));
        set(windowEnd,'String',num2str(opts.timeWindowMs(2)));
        draw_epoch;
    end

    function change_channel_count(~,~)
        n = str2double(get(channelEdit,'String'));
        if ~isfinite(n) || n<1 || n>306 || n~=floor(n)
            set(channelEdit,'String',num2str(opts.nChannels));
            errordlg('Enter an integer between 1 and 306.','Invalid channel count','modal');
            return;
        end
        opts.nChannels = n;
        draw_epoch;
    end

    function change_gain(~,~)
        gain = str2double(get(gainEdit,'String'));
        if ~isfinite(gain) || gain<=0
            set(gainEdit,'String',num2str(opts.traceGain));
            errordlg('Enter a positive display gain, for example 1 or 2.','Invalid trace gain','modal');
            return;
        end
        opts.traceGain = gain;
        draw_epoch;
    end

    function previous_epoch(~,~)
        position = mod(position-2,numel(groups{currentGroup}))+1; draw_epoch;
    end

    function next_epoch(~,~)
        position = mod(position,numel(groups{currentGroup}))+1; draw_epoch;
    end

    function random_epoch(~,~)
        rows = groups{currentGroup};
        patients = unique(subjects(rows),'stable');
        patient = patients(randi(stream,numel(patients)));
        positions = find(subjects(rows)==patient);
        position = positions(randi(stream,numel(positions))); draw_epoch;
    end

    function draw_epoch
        row = groups{currentGroup}(position);
        z = reshape(double(m.(xVar)(row,1:C,1:T)),[C T]);
        assert(all(isfinite(z(:))),'Nonfinite model input in %s row %d.',xVar,row);
        sensorType = get(sensorMenu,'Value');
        if sensorType==1, selected = magChannels;
        elseif sensorType==2, selected = gradChannels;
        else, selected = (1:C)'; end
        visible = timeMs>=opts.timeWindowMs(1) & timeMs<=opts.timeWindowMs(2);
        ranges = max(z(selected,visible),[],2)-min(z(selected,visible),[],2);
        [~,order] = sort(ranges,'descend');
        shown = selected(order(1:min(opts.nChannels,numel(order))));
        displayed = z(shown,:);
        % Median centering is for display only; z remains the model input.
        displayed = bsxfun(@minus,displayed,median(displayed(:,visible),2));
        spacing = max(0.25,1.2*max(max(displayed(:,visible),[],2)-min(displayed(:,visible),[],2)));
        offsets = (numel(shown)-1:-1:0)'*spacing;
        stacked = bsxfun(@plus,opts.traceGain*displayed,offsets);
        cla(axTraces);
        if sum(visible)<=15, marker='.'; else, marker='none'; end
        plot(axTraces,timeMs,stacked','Color',[0.05 0.25 0.65], ...
            'LineWidth',1.0,'Marker',marker,'MarkerSize',8);
        set(axTraces,'YTick',flipud(offsets),'YTickLabel',cellstr(flipud(labels(shown))), ...
            'TickLabelInterpreter','none','XLim',opts.timeWindowMs,'FontSize',10);
        visibleStacked = stacked(:,visible);
        limits = [min(visibleStacked(:))-spacing*0.2 max(visibleStacked(:))+spacing*0.2];
        ylim(axTraces,limits);
        line(axTraces,[0 0],limits,'Color',[0.6 0.1 0.1],'LineStyle','--');
        ylabel(axTraces,'Centered traces + display offsets');
        title(axTraces,sprintf('%s | %s row %d | %s', ...
            groupNames{currentGroup},xVar,row,char(subjects(row))),'Interpreter','none');
        xlabel(axTraces,sprintf('Time from saved epoch center (ms); display gain x%.3g',opts.traceGain));
        grid(axTraces,'on');
        cla(axRms);
        rmsTrace = sqrt(mean(z(selected,:).^2,1));
        plot(axRms,timeMs,rmsTrace,'Color',[0.1 0.1 0.1],'LineWidth',1.2, ...
            'Marker',marker,'MarkerSize',8);
        xlim(axRms,opts.timeWindowMs);
        ylim(axRms,[0 max(0.01,1.10*max(rmsTrace(visible)))]); grid(axRms,'on');
        limits = ylim(axRms);
        line(axRms,[0 0],limits,'Color',[0.6 0.1 0.1],'LineStyle','--');
        xlabel(axRms,'Time from saved epoch center (ms)');
        ylabel(axRms,'Standardized RMS');
        title(axRms,sprintf('RMS across all %d selected sensors (not physical GFP)',numel(selected)));
        text = sprintf(['Example %d / %d\nLabel: %d (1=spike)\nSplit: %s\n\nPatient: %s\nRun: %s\n\n' ...
            'Top %d sensors in visible window.\nDisplay: %g to %g ms (%d samples)\n' ...
            'Saved epoch: -250 to +500 ms\n306 channels, 200 Hz (5 ms/sample)\n' ...
            'Training normalization retained.\nTraces centered for display only.\nGain x%g; spacing %.3g units.\n' ...
            'RMS uses original model inputs.\nZero = saved epoch center.'], ...
            position,numel(groups{currentGroup}),y(row),char(splitName),char(subjects(row)), ...
            char(bases(row)),numel(shown),opts.timeWindowMs(1),opts.timeWindowMs(2), ...
            sum(visible),opts.traceGain,spacing);
        set(infoText,'String',text); drawnow;
    end
end

function ordered = patient_round_robin(rows,subjects)
patients = unique(subjects(rows),'stable');
buckets = cell(numel(patients),1); longest = 0;
for ii = 1:numel(patients)
    buckets{ii} = rows(subjects(rows)==patients(ii));
    longest = max(longest,numel(buckets{ii}));
end
ordered = zeros(numel(rows),1); cursor = 0;
for index = 1:longest
    for ii = 1:numel(buckets)
        if index<=numel(buckets{ii})
            cursor = cursor+1; ordered(cursor) = buckets{ii}(index);
        end
    end
end
end

