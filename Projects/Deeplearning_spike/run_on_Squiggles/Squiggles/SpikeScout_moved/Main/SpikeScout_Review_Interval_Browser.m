function fig = SpikeScout_Review_Interval_Browser(dataMat, Fs, view, originalCutoff, onRescan)
% Browse loaded waveforms on the recording-relative clock and select a time interval.
nSamples = size(dataMat, 2);
assert(nSamples >= 2 && ~isempty(view.rows), 'SpikeScout:BrowserData', ...
    'The interval browser needs at least two samples and one channel.');
windowSamples = min(nSamples, max(2, round(view.spanSec * Fs) + 1));
lastStart = nSamples - windowSamples + 1;
firstSample = min(lastStart, max(1, round(view.centerSec * Fs - (windowSamples - 1) / 2) + 1));
offsets = (numel(view.rows) - 1:-1:0)' * view.gap;
selection = [];
dragStart = [];
selectionPatch = [];
canScan = ~isempty(onRescan);

fig = figure('Name', 'SpikeScout recording browser', 'NumberTitle', 'off', ...
    'Tag', 'SpikeScoutReviewBrowser', 'Color', 'w', 'MenuBar', 'none', 'ToolBar', 'none', ...
    'Units', 'normalized', 'Position', [0.12 0.16 0.75 0.68], ...
    'WindowButtonDownFcn', @startDrag, 'WindowButtonMotionFcn', @moveDrag, ...
    'WindowButtonUpFcn', @endDrag, 'WindowKeyPressFcn', @onKey);
ax = axes('Parent', fig, 'Position', [0.10 0.24 0.86 0.69], 'NextPlot', 'replacechildren');
disableDefaultInteractivity(ax);
if ~isempty(ax.Toolbar), ax.Toolbar.Visible = 'off'; end
travel = max(1, lastStart - 1);
slider = uicontrol(fig, 'Style', 'slider', 'Units', 'normalized', ...
    'Position', [0.10 0.135 0.86 0.036], 'Min', 1, 'Max', max(2, lastStart), ...
    'Value', firstSample, 'SliderStep', min(1, [min(Fs, windowSamples - 1), windowSamples - 1] / travel), ...
    'TooltipString', 'Move through the recording', 'Callback', @drawWaveforms);
if lastStart == 1, set(slider, 'Enable', 'off'); end
status = uicontrol(fig, 'Style', 'text', 'Units', 'normalized', ...
    'Position', [0.10 0.048 0.40 0.044], 'HorizontalAlignment', 'left', 'BackgroundColor', 'w');
uicontrol(fig, 'Style', 'text', 'String', 'Cutoff (optional)', 'Units', 'normalized', ...
    'Position', [0.52 0.048 0.14 0.044], 'HorizontalAlignment', 'right', 'BackgroundColor', 'w');
cutoffEdit = uicontrol(fig, 'Style', 'edit', 'String', '', 'Units', 'normalized', ...
    'Position', [0.67 0.052 0.08 0.047], 'BackgroundColor', 'w');
if canScan
    set(cutoffEdit, 'TooltipString', sprintf('Leave blank to use the original cutoff (%g).', originalCutoff));
else
    set(cutoffEdit, 'Enable', 'off');
end
scanButton = uicontrol(fig, 'Style', 'pushbutton', 'String', 'Rescan selection', ...
    'Units', 'normalized', 'Position', [0.77 0.052 0.19 0.047], 'Enable', 'off', ...
    'TooltipString', 'Save the current review and open the selected interval as a separate review', ...
    'Callback', @rescanSelection);
drawWaveforms();

    function drawWaveforms(~, ~)
        first = min(lastStart, round(get(slider, 'Value')));
        samples = first:(first + windowSamples - 1);
        time = (samples - 1) / Fs;
        traces = view.scale(dataMat(view.rows, samples));
        set(ax, 'YLimMode', 'auto');
        plot(ax, time, traces' + offsets', 'Color', [0.13 0.27 0.57], 'LineWidth', 0.6);
        set(ax, 'XLim', time([1 end]), 'YTick', flipud(offsets), ...
            'YTickLabel', flipud(view.labels(:)), 'TickLabelInterpreter', 'none');
        xlabel(ax, 'Seconds from start of recording');
        title(ax, 'Drag horizontally on the traces to select an interval');
        limits = ylim(ax);
        ylim(ax, limits);
        marks = view.candidateSec(view.candidateSec >= time(1) & view.candidateSec <= time(end));
        if ~isempty(marks)
            xMarks = [marks(:)'; marks(:)'; nan(1, numel(marks))];
            yMarks = repmat([limits(:); NaN], 1, numel(marks));
            line(ax, xMarks(:), yMarks(:), 'Color', [0.70 0.29 0.23], 'LineStyle', ':', ...
                'HitTest', 'off', 'PickableParts', 'none');
        end
        selectionPatch = patch('Parent', ax, 'XData', repmat(time(1), 1, 4), ...
            'YData', limits([1 1 2 2]), 'FaceColor', [0.10 0.58 0.76], ...
            'FaceAlpha', 0.19, 'EdgeColor', 'none', 'HitTest', 'off', ...
            'PickableParts', 'none', 'Visible', 'off');
        showSelection(selection);
    end

    function startDrag(~, ~)
        if ~strcmp(get(fig, 'SelectionType'), 'normal'), return; end
        hit = hittest(fig);
        if ~isequal(hit, ax) && ~isequal(ancestor(hit, 'axes'), ax), return; end
        point = get(ax, 'CurrentPoint');
        limits = xlim(ax);
        vertical = ylim(ax);
        if point(1, 1) < limits(1) || point(1, 1) > limits(2) || ...
                point(1, 2) < vertical(1) || point(1, 2) > vertical(2)
            return;
        end
        dragStart = cursorTime();
        showSelection([dragStart dragStart]);
    end

    function moveDrag(~, ~)
        if isempty(dragStart), return; end
        showSelection(sort([dragStart cursorTime()]));
    end

    function endDrag(~, ~)
        if isempty(dragStart), return; end
        selection = sort([dragStart cursorTime()]);
        dragStart = [];
        if selection(1) == selection(2), selection = []; end
        showSelection(selection);
    end

    function t = cursorTime()
        point = get(ax, 'CurrentPoint');
        limits = xlim(ax);
        t = round(min(limits(2), max(limits(1), point(1, 1))) * Fs) / Fs;
    end

    function showSelection(interval)
        set(scanButton, 'Enable', 'off');
        if isempty(interval)
            set(selectionPatch, 'Visible', 'off');
            set(status, 'String', 'No interval selected');
        else
            set(selectionPatch, 'XData', interval([1 2 2 1]), 'Visible', 'on');
            set(status, 'String', sprintf('Selected %.3f to %.3f s', interval(1), interval(2)));
            if canScan && isempty(dragStart)
                set(scanButton, 'Enable', 'on');
            end
        end
    end

    function onKey(~, event)
        if strcmp(event.Key, 'escape')
            dragStart = [];
            selection = [];
            showSelection(selection);
        end
    end

    function rescanSelection(~, ~)
        if ~canScan || isempty(selection) || ~isempty(dragStart), return; end
        cutoff = originalCutoff;
        entered = strtrim(get(cutoffEdit, 'String'));
        if ~isempty(entered), cutoff = str2double(entered); end
        if ~isscalar(cutoff) || ~isfinite(cutoff) || cutoff < 0 || cutoff > 1
            errordlg('Enter a cutoff between 0 and 1, or leave it blank.', 'Invalid cutoff');
            return;
        end
        set(scanButton, 'Enable', 'off');
        try
            onRescan(selection, cutoff);
        catch ME
            if isgraphics(scanButton), set(scanButton, 'Enable', 'on'); end
            errordlg(ME.message, 'Could not rescan selection');
        end
    end
end
