function Step7c8_Run_Model_And_Review_Launcher()
%% ------------------------------------------------------------------------
% Step7c4_Run_Model_And_Review_Launcher.m
%
% Persistent GUI launcher for the model-review workflow:
%   1) choose a raw-data folder and see all FIF files
%   2) choose trained model + Step6 output folder + model-run settings
%   3) run the model on selected file(s)
%   4) open Step7a reviewer for selected/generated Step6 MAT files
%
% Designed for classic MATLAB figures/uicontrols for R2018a compatibility.
% -------------------------------------------------------------------------

clc;
fprintf('\nStep7c model-run/review control panel\n');

state = struct();
state.rawDir = pwd;
state.outDir = pwd;
state.modelFile = '';
state.rawFiles = {};
state.matFiles = {};
state.lastStep6Mat = '';
state.isBusy = false;

% DL model
% if exist('/data/MEG/Research/SpikeDetection/DL_model', 'dir')
%     modelGuess = dir('/data/MEG/Research/SpikeDetection/DL_model/Step5*.mat');
%     if ~isempty(modelGuess)
%         [~, idx] = max([modelGuess.datenum]);
%         state.modelFile = fullfile(modelGuess(idx).folder, modelGuess(idx).name);
%     end
% end
state.modelFile = '/data/MEG/Research/SpikeDetection/DL_model/Step5_lowmem_CNN1D_bp5_50_m250_p500_20260604_134703.mat';

if exist('/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500', 'dir')
    state.outDir = '/data/MEG/Research/SpikeDetection/DL_modeloutput/test';
end

fig = figure('Name','Step7c Run Model and Review','NumberTitle','off', ...
    'MenuBar','none','ToolBar','none','Units','normalized', ...
    'Position',[0.12 0.16 0.78 0.64],'Color',[0.94 0.94 0.94], ...
    'CloseRequestFcn',@on_close);

% Left panel: raw files
uicontrol(fig,'Style','text','Units','normalized','Position',[0.02 0.94 0.28 0.035], ...
    'String','Raw FIF files','HorizontalAlignment','left','FontWeight','bold','BackgroundColor',get(fig,'Color'));
rawDirEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.02 0.90 0.22 0.035], ...
    'String',state.rawDir,'HorizontalAlignment','left','Callback',@on_raw_dir_edit);
uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.245 0.90 0.055 0.035], ...
    'String','Browse','Callback',@browse_raw_dir);
recursiveChk = uicontrol(fig,'Style','checkbox','Units','normalized','Position',[0.02 0.86 0.13 0.030], ...
    'String','Recursive','Value',0,'BackgroundColor',get(fig,'Color'),'Callback',@refresh_raw_list);
uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.16 0.86 0.065 0.032], ...
    'String','Refresh','Callback',@refresh_raw_list);
uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.235 0.86 0.065 0.032], ...
    'String','Clear','Callback',@clear_raw_selection);
rawList = uicontrol(fig,'Style','listbox','Units','normalized','Position',[0.02 0.24 0.28 0.61], ...
    'String',{'No raw files loaded'},'Min',0,'Max',2,'HorizontalAlignment','left','FontName','Consolas','Callback',@on_raw_select);
rawInfo = uicontrol(fig,'Style','text','Units','normalized','Position',[0.02 0.205 0.28 0.025], ...
    'String','','HorizontalAlignment','left','BackgroundColor',get(fig,'Color'));

% Middle panel: common settings/actions
uicontrol(fig,'Style','text','Units','normalized','Position',[0.33 0.94 0.42 0.035], ...
    'String','Run setup','HorizontalAlignment','left','FontWeight','bold','BackgroundColor',get(fig,'Color'));

uicontrol(fig,'Style','text','Units','normalized','Position',[0.33 0.895 0.42 0.026], ...
    'String','Detector','HorizontalAlignment','left','FontWeight','bold','BackgroundColor',get(fig,'Color'));
uicontrol(fig,'Style','text','Units','normalized','Position',[0.33 0.858 0.08 0.025], ...
    'String','Detector','HorizontalAlignment','left','BackgroundColor',get(fig,'Color'));
detectorPopup = uicontrol(fig,'Style','popupmenu','Units','normalized','Position',[0.41 0.855 0.17 0.035], ...
    'String',{'DL model','Classic detector'},'Value',1,'Callback',@on_detector_change);
runnerEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.70 0.90 0.01 0.01], ...
    'String','Step6_Run_Model_On_One_Raw','Visible','off');

uicontrol(fig,'Style','text','Units','normalized','Position',[0.33 0.812 0.42 0.026], ...
    'String','Files','HorizontalAlignment','left','FontWeight','bold','BackgroundColor',get(fig,'Color'));
uicontrol(fig,'Style','text','Units','normalized','Position',[0.33 0.775 0.08 0.025], ...
    'String','DL model','HorizontalAlignment','left','BackgroundColor',get(fig,'Color'));
modelEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.41 0.770 0.30 0.035], ...
    'String',state.modelFile,'HorizontalAlignment','left','Callback',@on_model_edit);
uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.715 0.770 0.055 0.035], ...
    'String','Browse','Callback',@browse_model);
uicontrol(fig,'Style','text','Units','normalized','Position',[0.33 0.735 0.08 0.025], ...
    'String','Output','HorizontalAlignment','left','BackgroundColor',get(fig,'Color'));
outDirEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.41 0.730 0.30 0.035], ...
    'String',state.outDir,'HorizontalAlignment','left','Callback',@on_out_dir_edit);
uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.715 0.730 0.055 0.035], ...
    'String','Browse','Callback',@browse_out_dir);

uicontrol(fig,'Style','text','Units','normalized','Position',[0.33 0.682 0.42 0.026], ...
    'String','Scan window','HorizontalAlignment','left','FontWeight','bold','BackgroundColor',get(fig,'Color'));
uicontrol(fig,'Style','text','Units','normalized','Position',[0.33 0.645 0.08 0.025], ...
    'String','Filter','HorizontalAlignment','left','BackgroundColor',get(fig,'Color'));
bpChk = uicontrol(fig,'Style','checkbox','Units','normalized','Position',[0.39 0.641 0.030 0.032], ...
    'String','','Value',1,'BackgroundColor',get(fig,'Color'));
bpLowEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.425 0.641 0.055 0.033],'String','5');
uicontrol(fig,'Style','text','Units','normalized','Position',[0.485 0.646 0.025 0.025], ...
    'String','to','HorizontalAlignment','center','BackgroundColor',get(fig,'Color'));
bpHighEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.515 0.641 0.055 0.033],'String','50');
uicontrol(fig,'Style','text','Units','normalized','Position',[0.575 0.646 0.05 0.025], ...
    'String','Hz','HorizontalAlignment','left','BackgroundColor',get(fig,'Color'));
reviewAfterChk = uicontrol(fig,'Style','checkbox','Units','normalized','Position',[0.60 0.641 0.16 0.032], ...
    'String','Open reviewer after run','Value',1,'BackgroundColor',get(fig,'Color'));
stopOnErrorChk = uicontrol(fig,'Style','checkbox','Units','normalized','Position',[0.60 0.606 0.14 0.032], ...
    'String','Stop on error','Value',0,'BackgroundColor',get(fig,'Color'));

% Optional time interval
uicontrol(fig,'Style','text','Units','normalized','Position',[0.33 0.605 0.08 0.025], ...
    'String','Interval s','HorizontalAlignment','left','BackgroundColor',get(fig,'Color'));
startSecEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.405 0.601 0.065 0.033], ...
    'String','','HorizontalAlignment','left','TooltipString','Optional scan start time in seconds. Leave blank for start of file.');
uicontrol(fig,'Style','text','Units','normalized','Position',[0.475 0.606 0.025 0.025], ...
    'String','to','HorizontalAlignment','center','BackgroundColor',get(fig,'Color'));
endSecEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.505 0.601 0.065 0.033], ...
    'String','','HorizontalAlignment','left','TooltipString','Optional scan end time in seconds. Leave blank for end of file.');
intervalNote = uicontrol(fig,'Style','text','Units','normalized','Position',[0.33 0.575 0.27 0.020], ...
    'String','blank = full recording','HorizontalAlignment','left','BackgroundColor',get(fig,'Color'),'ForegroundColor',[0.25 0.25 0.25]);

% Detector-specific parameters
uicontrol(fig,'Style','text','Units','normalized','Position',[0.33 0.532 0.42 0.026], ...
    'String','Detector settings','HorizontalAlignment','left','FontWeight','bold','BackgroundColor',get(fig,'Color'));
uicontrol(fig,'Style','text','Units','normalized','Position',[0.33 0.497 0.08 0.025], ...
    'String','DL preset','HorizontalAlignment','left','BackgroundColor',get(fig,'Color'));
dlPresetPopup = uicontrol(fig,'Style','popupmenu','Units','normalized','Position',[0.405 0.493 0.20 0.033], ...
    'String',{'Manual/current','Balanced','Faster/fewer','Sensitive/slower','Very sensitive'},'Value',2,'Callback',@on_dl_preset_change);
snapGfpChk = uicontrol(fig,'Style','checkbox','Units','normalized','Position',[0.615 0.493 0.16 0.030], ...
        'String','Snap to GFP peak','Value',1,'BackgroundColor',get(fig,'Color'), ...
        'TooltipString','After DL detection, refine each candidate time to local GFP peak and use corrected time as eventTimeSec.');
uicontrol(fig,'Style','text','Units','normalized','Position',[0.33 0.457 0.08 0.025], ...
    'String','DL prob','HorizontalAlignment','left','BackgroundColor',get(fig,'Color'));
thrEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.405 0.453 0.055 0.033],'String','0.75');
uicontrol(fig,'Style','text','Units','normalized','Position',[0.475 0.457 0.07 0.025], ...
    'String','Stride s','HorizontalAlignment','left','BackgroundColor',get(fig,'Color'));
strideEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.545 0.453 0.055 0.033],'String','0.025');
uicontrol(fig,'Style','text','Units','normalized','Position',[0.615 0.457 0.055 0.025], ...
    'String','DL sep','HorizontalAlignment','left','BackgroundColor',get(fig,'Color'));
sepEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.67 0.453 0.055 0.033],'String','0.150');
uicontrol(fig,'Style','text','Units','normalized','Position',[0.33 0.417 0.08 0.025], ...
    'String','Batch','HorizontalAlignment','left','BackgroundColor',get(fig,'Color'));
batchEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.405 0.413 0.055 0.033],'String','256');
uicontrol(fig,'Style','text','Units','normalized','Position',[0.475 0.417 0.08 0.025], ...
    'String','Classic z','HorizontalAlignment','left','BackgroundColor',get(fig,'Color'));
classicZEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.555 0.413 0.055 0.033],'String','5');
uicontrol(fig,'Style','text','Units','normalized','Position',[0.625 0.417 0.08 0.025], ...
    'String','Classic sep','HorizontalAlignment','left','BackgroundColor',get(fig,'Color'));
classicSepEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.71 0.413 0.055 0.033],'String','0.200');
dlPresetNote = uicontrol(fig,'Style','text','Units','normalized','Position',[0.33 0.382 0.43 0.020], ...
    'String','','HorizontalAlignment','left','BackgroundColor',get(fig,'Color'),'ForegroundColor',[0.25 0.25 0.25],'FontSize',8);

uicontrol(fig,'Style','text','Units','normalized','Position',[0.33 0.342 0.42 0.026], ...
    'String','Actions','HorizontalAlignment','left','FontWeight','bold','BackgroundColor',get(fig,'Color'));
runBtn = uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.33 0.305 0.12 0.038], ...
    'String','Run','FontWeight','bold','Callback',@(~,~)run_selected(false));
runReviewBtn = uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.465 0.305 0.14 0.038], ...
    'String','Run + review','FontWeight','bold','Callback',@(~,~)run_selected(true));
reviewRawBtn = uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.620 0.305 0.15 0.038], ...
    'String','Review raw output','Callback',@review_output_for_selected_raw);
reviewMatBtn = uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.33 0.258 0.17 0.035], ...
    'String','Review selected MAT','Callback',@review_selected_mat);
chooseMatBtn = uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.515 0.258 0.13 0.035], ...
    'String','Choose MAT...','Callback',@choose_and_review_mat);
refreshMatBtn = uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.660 0.258 0.055 0.035], ...
    'String','Refresh','Callback',@refresh_mat_list);
openFolderBtn = uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.720 0.258 0.050 0.035], ...
    'String','Folder','Callback',@open_output_folder);
uicontrol(fig,'Style','text','Units','normalized','Position',[0.33 0.218 0.42 0.025], ...
    'String','Status / log','HorizontalAlignment','left','FontWeight','bold','BackgroundColor',get(fig,'Color'));
statusBox = uicontrol(fig,'Style','listbox','Units','normalized','Position',[0.33 0.08 0.44 0.14], ...
    'String',{'Ready.'},'FontName','Consolas','HorizontalAlignment','left');

% Right panel: existing Step6 MAT outputs
uicontrol(fig,'Style','text','Units','normalized','Position',[0.79 0.94 0.19 0.035], ...
    'String','Existing Step6 outputs','HorizontalAlignment','left','FontWeight','bold','BackgroundColor',get(fig,'Color'));
matFilterEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.79 0.90 0.14 0.035], ...
    'String','*candidates*refined_full.mat','HorizontalAlignment','left','Callback',@refresh_mat_list);
uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.935 0.90 0.045 0.035], ...
    'String','Find','Callback',@refresh_mat_list);
matList = uicontrol(fig,'Style','listbox','Units','normalized','Position',[0.79 0.20 0.19 0.69], ...
    'String',{'No MAT files loaded'},'Min',0,'Max',2,'FontName','Consolas','Callback',@on_mat_select);
matInfo = uicontrol(fig,'Style','text','Units','normalized','Position',[0.79 0.165 0.19 0.025], ...
    'String','','HorizontalAlignment','left','BackgroundColor',get(fig,'Color'));

helpText = ['Workflow: select raw FIF file(s), choose Detector, set the scan window, then Run. ' ...
    'DL presets trade speed vs sensitivity; Snap shifts saved event times to the nearest local GFP peak after detection.'];
uicontrol(fig,'Style','text','Units','normalized','Position',[0.02 0.025 0.96 0.035], ...
    'String',helpText,'HorizontalAlignment','left','BackgroundColor',get(fig,'Color'));

on_dl_preset_change([],[]);
on_detector_change([],[]);
refresh_raw_list();
refresh_mat_list();

    function on_close(~,~)
        delete(fig);
    end

    function set_busy(tf)
        state.isBusy = logical(tf);
        en = 'on';
        if state.isBusy, en = 'off'; end
        set([runBtn runReviewBtn reviewRawBtn reviewMatBtn chooseMatBtn refreshMatBtn openFolderBtn],'Enable',en);
        drawnow;
    end

    function append_log(msg,varargin)
        if nargin > 1, msg = sprintf(msg,varargin{:}); end
        old = get(statusBox,'String');
        if ischar(old), old = cellstr(old); end
        old{end+1} = sprintf('%s  %s',datestr(now,'HH:MM:SS'),msg);
        if numel(old) > 200, old = old(end-199:end); end
        set(statusBox,'String',old,'Value',numel(old));
        fprintf('%s\n',msg);
        drawnow;
    end

    function on_raw_dir_edit(~,~)
        state.rawDir = strtrim(get(rawDirEdit,'String'));
        refresh_raw_list();
    end

    function on_out_dir_edit(~,~)
        state.outDir = strtrim(get(outDirEdit,'String'));
        refresh_mat_list();
    end

    function on_model_edit(~,~)
        state.modelFile = strtrim(get(modelEdit,'String'));
    end

    function mode = selected_detector_mode()
        v = get(detectorPopup,'Value');
        if v == 2
            mode = 'classic';
        else
            mode = 'dl';
        end
    end

    function on_detector_change(~,~)
        mode = selected_detector_mode();
        switch lower(mode)
            case 'classic'
                set(runnerEdit,'String','Step6_Run_Classic_Spike_Detector_On_One_Raw');
                set(dlPresetPopup,'Enable','off');
                set(snapGfpChk,'Enable','off');
                set(dlPresetNote,'String','Classic: z is transient threshold; Classic sep is minimum interval between accepted detections.');
            otherwise
                set(runnerEdit,'String','Step6_Run_Model_On_One_Raw');
                set(dlPresetPopup,'Enable','on');
                set(snapGfpChk,'Enable','on');
                update_dl_preset_note();
        end
    end

    function on_dl_preset_change(~,~)
        names = get(dlPresetPopup,'String');
        if ischar(names), names = cellstr(names); end
        preset = names{get(dlPresetPopup,'Value')};
        switch lower(preset)
            case 'balanced'
                set(thrEdit,'String','0.75');
                set(strideEdit,'String','0.025');
                set(sepEdit,'String','0.150');
                set(batchEdit,'String','256');
            case 'faster/fewer'
                set(thrEdit,'String','0.90');
                set(strideEdit,'String','0.050');
                set(sepEdit,'String','0.200');
                set(batchEdit,'String','512');
            case 'sensitive/slower'
                set(thrEdit,'String','0.70');
                set(strideEdit,'String','0.020');
                set(sepEdit,'String','0.120');
                set(batchEdit,'String','256');
            case 'very sensitive'
                set(thrEdit,'String','0.60');
                set(strideEdit,'String','0.010');
                set(sepEdit,'String','0.100');
                set(batchEdit,'String','128');
        end
        update_dl_preset_note();
    end

    function preset = get_selected_dl_preset_name()
        names = get(dlPresetPopup,'String');
        if ischar(names), names = cellstr(names); end
        preset = names{get(dlPresetPopup,'Value')};
    end

    function update_dl_preset_note()
        preset = get_selected_dl_preset_name();
        switch lower(preset)
            case 'balanced'
                msg = 'Balanced: moderate candidates/runtime.';
            case 'faster/fewer'
                msg = 'Faster: fewer candidates, may miss subtle spikes.';
            case 'sensitive/slower'
                msg = 'Sensitive: more candidates, slower review.';
            case 'very sensitive'
                msg = 'Very sensitive: dense scan, many candidates.';
            otherwise
                msg = 'Manual: edit prob/stride/sep/batch.';
        end
        set(dlPresetNote,'String',msg);
    end

    function browse_raw_dir(~,~)
        d = uigetdir(state.rawDir,'Choose raw FIF folder');
        if isequal(d,0), return; end
        state.rawDir = d;
        set(rawDirEdit,'String',d);
        refresh_raw_list();
    end

    function browse_out_dir(~,~)
        d = uigetdir(state.outDir,'Choose Step6 output folder');
        if isequal(d,0), return; end
        state.outDir = d;
        set(outDirEdit,'String',d);
        refresh_mat_list();
    end

    function browse_model(~,~)
        startDir = pwd;
        if ~isempty(state.modelFile) && exist(fileparts(state.modelFile),'dir') == 7
            startDir = fileparts(state.modelFile);
        end
        [f,d] = uigetfile({'*.mat','MAT files (*.mat)'},'Choose trained model MAT',startDir);
        if isequal(f,0), return; end
        state.modelFile = fullfile(d,f);
        set(modelEdit,'String',state.modelFile);
    end

    function refresh_raw_list(varargin)
        state.rawDir = strtrim(get(rawDirEdit,'String'));
        if exist(state.rawDir,'dir') ~= 7
            state.rawFiles = {};
            set(rawList,'String',{'Raw folder not found'},'Value',1);
            set(rawInfo,'String','0 files');
            append_log('Raw folder not found: %s',state.rawDir);
            return;
        end
        state.rawFiles = find_files(state.rawDir,{'*.fif','*.fif.gz'},get(recursiveChk,'Value') ~= 0);
        labels = make_display_names(state.rawFiles,state.rawDir);
        if isempty(labels), labels = {'No *.fif or *.fif.gz files found'}; end
        set(rawList,'String',labels,'Value',min(1,numel(labels)));
        set(rawInfo,'String',sprintf('%d raw files',numel(state.rawFiles)));
        append_log('Loaded %d raw files from %s',numel(state.rawFiles),state.rawDir);
    end

    function refresh_mat_list(varargin)
        state.outDir = strtrim(get(outDirEdit,'String'));
        if exist(state.outDir,'dir') ~= 7
            state.matFiles = {};
            set(matList,'String',{'Output folder not found'},'Value',1);
            set(matInfo,'String','0 files');
            append_log('Output folder not found: %s',state.outDir);
            return;
        end
        pat = strtrim(get(matFilterEdit,'String'));
        if isempty(pat), pat = '*candidates*refined_full.mat'; end
        state.matFiles = find_files(state.outDir,{pat},false);
        labels = make_display_names(state.matFiles,state.outDir);
        if isempty(labels), labels = {'No matching Step6 MAT files found'}; end
        set(matList,'String',labels,'Value',min(1,numel(labels)));
        set(matInfo,'String',sprintf('%d MAT files',numel(state.matFiles)));
    end

    function clear_raw_selection(~,~)
        if isempty(state.rawFiles), return; end
        set(rawList,'Value',[]);
    end

    function on_raw_select(~,~)
        idx = get(rawList,'Value');
        if isempty(state.rawFiles) || isempty(idx) || max(idx) > numel(state.rawFiles), return; end
        append_log('Selected %d raw file(s).',numel(idx));
    end

    function on_mat_select(~,~)
        idx = get(matList,'Value');
        if isempty(state.matFiles) || isempty(idx) || max(idx) > numel(state.matFiles), return; end
        append_log('Selected %d Step6 MAT file(s).',numel(idx));
    end

    function [tStartSec, tEndSec] = read_interval_seconds()
        startStr = strtrim(get(startSecEdit,'String'));
        endStr = strtrim(get(endSecEdit,'String'));
        tStartSec = str2double(startStr);
        tEndSec = str2double(endStr);
        if isempty(startStr)
            tStartSec = nan;
        end
        if isempty(endStr)
            tEndSec = nan;
        end
        if ~isempty(startStr) && ~isfinite(tStartSec)
            error('Interval start must be numeric or blank.');
        end
        if ~isempty(endStr) && ~isfinite(tEndSec)
            error('Interval end must be numeric or blank.');
        end
        if isfinite(tStartSec) && tStartSec < 0
            error('Interval start must be >= 0 sec.');
        end
        if isfinite(tEndSec) && tEndSec <= 0
            error('Interval end must be > 0 sec.');
        end
        if isfinite(tStartSec) && isfinite(tEndSec) && tEndSec <= tStartSec
            error('Interval end must be greater than interval start.');
        end
    end

    function optsRun = read_run_options(runMode)
        if nargin < 1 || isempty(runMode), runMode = selected_detector_mode(); end
        state.modelFile = strtrim(get(modelEdit,'String'));
        state.outDir = strtrim(get(outDirEdit,'String'));
        if exist(state.outDir,'dir') ~= 7, mkdir(state.outDir); end

        bpLow = read_number(bpLowEdit,'Filter low');
        bpHigh = read_number(bpHighEdit,'Filter high');
        if get(bpChk,'Value') ~= 0 && bpLow >= bpHigh
            error('Filter low must be less than high.');
        end

        optsRun = struct();
        optsRun.modelFile = state.modelFile;
        optsRun.step6OutDir = state.outDir;
        optsRun.outDir = state.outDir;
        optsRun.useBandpass = get(bpChk,'Value') ~= 0;
        optsRun.bpFreq = [bpLow bpHigh];
        [tStartSec, tEndSec] = read_interval_seconds();
        optsRun.tStartSec = tStartSec;
        optsRun.tEndSec = tEndSec;
        optsRun.refineToGfpPeak = false;
        optsRun.refineWinSec = 0.150;
        optsRun.useRefinedTimeForEvent = false;
        optsRun.refineMetric = 'global_gfp';

        switch lower(runMode)
            case 'classic'
                zThresh = read_number(classicZEdit,'Classic z-threshold');
                minSeparationSec = read_number(classicSepEdit,'Classic minimum separation');
                optsRun.probThreshold = zThresh;        % reused by Step7c logging
                optsRun.classicZThresh = zThresh;
                optsRun.classicMinIntervalSec = minSeparationSec;
                optsRun.classicSpikeBand = [bpLow bpHigh];
                optsRun.scanStrideSec = nan;
                optsRun.minSeparationSec = minSeparationSec;
                optsRun.miniBatchSize = 1;

            otherwise
                probThreshold = read_number(thrEdit,'DL probability threshold');
                scanStrideSec = read_number(strideEdit,'DL scan stride');
                minSeparationSec = read_number(sepEdit,'DL minimum separation');
                miniBatchSize = round(read_number(batchEdit,'DL batch size'));
                if isempty(state.modelFile) || exist(state.modelFile,'file') ~= 2
                    error('Model file does not exist:\n%s',state.modelFile);
                end
                if miniBatchSize < 1, error('DL batch size must be positive.'); end
                optsRun.probThreshold = probThreshold;
                optsRun.scanStrideSec = scanStrideSec;
                optsRun.minSeparationSec = minSeparationSec;
                optsRun.miniBatchSize = miniBatchSize;
                optsRun.dlPreset = get_selected_dl_preset_name();
                optsRun.refineToGfpPeak = get(snapGfpChk,'Value') ~= 0;
                optsRun.useRefinedTimeForEvent = optsRun.refineToGfpPeak;
                optsRun.refineWinSec = 0.150;
                optsRun.refineMetric = 'global_gfp';
        end
    end
    function val = read_number(h,label)
        val = str2double(strtrim(get(h,'String')));
        if ~isfinite(val), error('%s must be numeric.',label); end
    end

    function run_selected(forceReview, runMode)
        if nargin < 2 || isempty(runMode), runMode = selected_detector_mode(); end
        if state.isBusy, return; end
        idx = get(rawList,'Value');
        if isempty(state.rawFiles) || isempty(idx) || max(idx) > numel(state.rawFiles)
            append_log('No raw file selected.');
            return;
        end
        switch lower(runMode)
            case 'classic'
                runnerName = 'Step6_Run_Classic_Spike_Detector_On_One_Raw';
                detectorLabel = 'classic';
            otherwise
                runnerName = 'Step6_Run_Model_On_One_Raw';
                detectorLabel = 'DL';
        end
        set(runnerEdit,'String',runnerName);
        openReview = forceReview || (get(reviewAfterChk,'Value') ~= 0);
        stopOnError = get(stopOnErrorChk,'Value') ~= 0;
        set_busy(true);
        try
            optsRun = read_run_options(runMode);
            append_log('Starting %s Step6 for %d selected raw file(s).',detectorLabel,numel(idx));
            if isfinite(optsRun.tStartSec) || isfinite(optsRun.tEndSec)
                append_log('Interval scan: %.3f-%.3f sec', optsRun.tStartSec, optsRun.tEndSec);
            end
            if isfield(optsRun,'refineToGfpPeak') && optsRun.refineToGfpPeak
                append_log('Step6 GFP snap: ON (eventTimeSec uses local GFP peak, win +/- %.3f s)', optsRun.refineWinSec);
            end
            for kk = 1:numel(idx)
                rawFile = state.rawFiles{idx(kk)};
                try
                    append_log('[%d/%d] Running %s: %s',kk,numel(idx),detectorLabel,file_name_only(rawFile));
                    optsRun.rawFile = rawFile;
                    step6Mat = run_step6_runner(runnerName,rawFile,state.modelFile,state.outDir,optsRun);
                    if isempty(step6Mat), step6Mat = find_newest_step6_output(rawFile,state.outDir); end
                    if isempty(step6Mat) || exist(step6Mat,'file') ~= 2
                        error('Could not identify Step6 output MAT for %s.',rawFile);
                    end
                    validate_step6_mat(step6Mat);
                    state.lastStep6Mat = step6Mat;
                    append_log('Saved/selected Step6 MAT: %s',file_name_only(step6Mat));
                    refresh_mat_list();
                    select_mat_in_list(step6Mat);
                    if openReview, open_step7a_review(step6Mat); end
                catch ME
                    append_log('ERROR for %s: %s',file_name_only(rawFile),ME.message);
                    if stopOnError, rethrow(ME); end
                end
            end
            append_log('Done.');
        catch ME
            append_log('Run stopped: %s',ME.message);
        end
        set_busy(false);
    end
    function review_output_for_selected_raw(~,~)
        idx = get(rawList,'Value');
        if isempty(state.rawFiles) || isempty(idx) || idx(1) > numel(state.rawFiles)
            append_log('Select one raw file first.'); return;
        end
        step6Mat = find_newest_step6_output(state.rawFiles{idx(1)},state.outDir);
        if isempty(step6Mat), append_log('No Step6 MAT found for selected raw file in output folder.'); return; end
        open_step7a_review(step6Mat);
    end

    function review_selected_mat(~,~)
        idx = get(matList,'Value');
        if isempty(state.matFiles) || isempty(idx) || max(idx) > numel(state.matFiles)
            append_log('No Step6 MAT selected.'); return;
        end
        for kk = 1:numel(idx)
            open_step7a_review(state.matFiles{idx(kk)});
        end
    end

    function choose_and_review_mat(~,~)
        [f,d] = uigetfile({'*.mat','MAT files (*.mat)'},'Choose Step6 candidate MAT',state.outDir);
        if isequal(f,0), return; end
        open_step7a_review(fullfile(d,f));
    end

    function open_output_folder(~,~)
        state.outDir = strtrim(get(outDirEdit,'String'));
        if exist(state.outDir,'dir') ~= 7
            append_log('Output folder not found: %s',state.outDir); return;
        end
        if ispc, winopen(state.outDir); else, append_log('Output folder: %s',state.outDir); end
    end

    function select_mat_in_list(step6Mat)
        if isempty(state.matFiles), return; end
        hit = find(strcmp(state.matFiles,step6Mat),1,'first');
        if ~isempty(hit), set(matList,'Value',hit); end
    end
end

function files = find_files(rootDir,patterns,recursive)
files = {};
if exist(rootDir,'dir') ~= 7, return; end
for pp = 1:numel(patterns)
    L = dir(fullfile(rootDir,patterns{pp}));
    for ii = 1:numel(L)
        if ~L(ii).isdir
            files{end+1,1} = fullfile(L(ii).folder,L(ii).name); %#ok<AGROW>
        end
    end
end
if recursive
    D = dir(rootDir);
    for ii = 1:numel(D)
        if D(ii).isdir && ~strcmp(D(ii).name,'.') && ~strcmp(D(ii).name,'..')
            subFiles = find_files(fullfile(rootDir,D(ii).name),patterns,true);
            files = [files; subFiles(:)]; %#ok<AGROW>
        end
    end
end
files = unique(files,'stable');
end

function labels = make_display_names(files,rootDir)
labels = cell(size(files));
for ii = 1:numel(files)
    f = files{ii};
    if strncmp(f,rootDir,numel(rootDir))
        lab = f(numel(rootDir)+1:end);
        if ~isempty(lab) && (lab(1) == filesep || lab(1) == '/' || lab(1) == '\')
            lab = lab(2:end);
        end
    else
        lab = file_name_only(f);
    end
    labels{ii} = lab;
end
end

function name = file_name_only(filePath)
[~,n,e] = fileparts(filePath);
if strcmpi(e,'.gz')
    [~,n2,e2] = fileparts(n);
    name = [n2 e2 e];
else
    name = [n e];
end
end

function tf = is_classic_runner(runnerName)
tf = strcmpi(strtrim(runnerName), 'Step6_Run_Classic_Spike_Detector_On_One_Raw') || ...
     strcmpi(strtrim(runnerName), 'Step6_Run_Classic_MEG_Spike_Detector_On_One_Raw') || ...
     contains(lower(strtrim(runnerName)), 'classic');
end
function step6Mat = run_step6_runner(runnerName,rawFile,modelFile,outDir,optsRun)
step6Mat = '';
if exist(runnerName,'file') ~= 2
    error(['Step6 runner function was not found on the MATLAB path:\n%s\n\n' ...
        'Add the folder containing your Step6 model-run function.'],runnerName);
end
if ~is_classic_runner(runnerName) && (isempty(modelFile) || exist(modelFile,'file') ~= 2)
    error('Model file is missing or not found:\n%s',modelFile);
end
if isempty(rawFile) || exist(rawFile,'file') ~= 2
    error('Raw FIF file is missing or not found:\n%s',rawFile);
end
if isempty(outDir) || exist(outDir,'dir') ~= 7
    mkdir(outDir);
end

fprintf('\nRunning Step6 function %s...\n',runnerName);
fprintf('  raw:   %s\n',rawFile);
if isempty(modelFile)
    fprintf('  model: <not used>\n');
else
    fprintf('  model: %s\n',modelFile);
end
fprintf('  out:   %s\n',outDir);
fprintf('  threshold %.3f | stride %.3f s | minSep %.3f s | batch %d\n', ...
    optsRun.probThreshold, optsRun.scanStrideSec, optsRun.minSeparationSec, optsRun.miniBatchSize);
drawnow;
tStep6 = tic;

try
    out = feval(runnerName,rawFile,modelFile,outDir,optsRun);
catch ME1
    if strcmp(runnerName,'Step6_Run_Model_On_One_Raw') || is_classic_runner(runnerName)
        fprintf(2,'\n%s failed after %.1f sec. Keeping the original error.\n',runnerName,toc(tStep6));
        rethrow(ME1);
    end
    try
        out = feval(runnerName,rawFile,modelFile,outDir);
    catch ME2
        try
            out = feval(runnerName,optsRun);
        catch ME3
            fprintf(2,'\nAll Step6 call signatures failed.\n');
            fprintf(2,'Attempt 1: %s(rawFile, modelFile, outDir, optsRun)\n%s\n',runnerName,ME1.message);
            fprintf(2,'Attempt 2: %s(rawFile, modelFile, outDir)\n%s\n',runnerName,ME2.message);
            fprintf(2,'Attempt 3: %s(optsRun)\n%s\n',runnerName,ME3.message);
            rethrow(ME3);
        end
    end
end
fprintf('Step6 returned after %.1f sec.\n',toc(tStep6));
step6Mat = parse_step6_output(out);
end

function step6Mat = parse_step6_output(out)
step6Mat = '';
if ischar(out)
    if exist(out,'file') == 2, step6Mat = out; end
    return;
end
if exist('isstring','builtin') && isstring(out)
    val = char(out);
    if exist(val,'file') == 2, step6Mat = val; end
    return;
end
if isstruct(out)
    fields = {'outMat','step6Mat','step6MatFile','candidateMat','fullMat'};
    for ii = 1:numel(fields)
        f = fields{ii};
        if isfield(out,f) && ~isempty(out.(f))
            val = char(out.(f));
            if exist(val,'file') == 2
                step6Mat = val;
                return;
            end
        end
    end
end
end

function step6Mat = find_newest_step6_output(rawFile,outDir)
step6Mat = '';
[~,rawBase] = fileparts(rawFile);
rawBase = regexprep(rawBase,'\.fif$','');
patterns = {[rawBase '*model_candidates*refined_full.mat'], [rawBase '*classic*candidates*refined_full.mat'], ...
    [rawBase '*model_candidates*.mat'], [rawBase '*classic*candidates*.mat'], ...
    '*model_candidates*refined_full.mat', '*classic*candidates*refined_full.mat', ...
    '*model_candidates*.mat', '*classic*candidates*.mat'};
bestTime = -inf;
for pp = 1:numel(patterns)
    L = dir(fullfile(outDir,patterns{pp}));
    for ii = 1:numel(L)
        if L(ii).datenum > bestTime
            bestTime = L(ii).datenum;
            step6Mat = fullfile(L(ii).folder,L(ii).name);
        end
    end
    if ~isempty(step6Mat) && pp <= 2, return; end
end
end

function validate_step6_mat(step6Mat)
S = load(step6Mat,'Tfull','opts');
if ~isfield(S,'Tfull')
    error('Selected MAT does not contain Tfull:\n%s',step6Mat);
end
if ~isfield(S,'opts')
    warning('Selected MAT does not contain opts. Step7a may still open, but raw file recovery may fail.');
elseif ~isfield(S.opts,'rawFile') || isempty(S.opts.rawFile)
    warning('Step6 opts.rawFile is missing. Step7a may not know which FIF to load.');
end
fprintf('Validated Step6 MAT: %d candidates.\n',height(S.Tfull));
end

function open_step7a_review(step6Mat)
[step6OutDir,fileName,ext] = fileparts(step6Mat);
filePattern = [fileName ext];
reviewerCandidates = { ...
    'Step7a32_Interactive_Review_Completed_Model_Events'};
reviewerName = '';
skipped = {};
for ii = 1:numel(reviewerCandidates)
    cand = reviewerCandidates{ii};
    if exist(cand,'file') ~= 2
        continue;
    end
    try
        nIn = nargin(cand);
    catch
        nIn = -1;
    end
    if nIn < 0 || nIn >= 2
        reviewerName = cand;
        break;
    else
        skipped{end+1,1} = sprintf('%s accepts %d input(s)', cand, nIn); %#ok<AGROW>
    end
end
if isempty(reviewerName)
    msg = sprintf('No two-input Step7a reviewer function was found on the MATLAB path.');
    if ~isempty(skipped)
        msg = sprintf('%s\nFound but skipped:\n  %s', msg, strjoin(skipped, '\n  '));
    end
    error('%s\n\nUse Step7a8/Step7a9, or update Step7a_Interactive_Review_Completed_Model_Events to accept (filePattern, step6OutDir).', msg);
end
fprintf('\nOpening %s for:\n%s\n',reviewerName,step6Mat);
feval(reviewerName,filePattern,step6OutDir);
end
