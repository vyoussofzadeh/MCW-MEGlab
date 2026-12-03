function Run_Model_And_Review_Launcher()
%#function Interactive_Review_Completed_Model_Events
%#function Run_Model_On_One_Raw
%#function Run_Feature_Classifier_On_One_Raw
%#function SpikeScout_Compute_Epoch_Features
%#function fitclinear
%#function Run_Classic_Spike_Detector_On_One_Raw
%#function Batch_Compute_Automatic_Feedback
%% ------------------------------------------------------------------------
% Run_Model_And_Review_Launcher.m
%
% SpikeScout launcher for MEG spike candidate detection and review:
%   1) choose a raw-data folder and see all FIF files
%   2) choose trained model + output folder + detection settings
%   3) run the model on selected file(s)
%   4) open the interactive reviewer for selected/generated candidate files
%
% Designed for classic MATLAB figures/uicontrols for R2018a compatibility.
% -------------------------------------------------------------------------

clc;
appVersion = 'v2026.09.01';
appTitle = ['SpikeScout ' appVersion];
fprintf('\n%s model-run/review control panel\n', appTitle);

state = struct();
state.rawDir = pwd;
state.outDir = pwd;
state.modelFile = '';
state.rawFiles = {};
state.rawListFiles = {};
state.rawListIsFile = [];
state.rawListFolderKeys = {};
state.rawFileFolderKeys = {};
state.rawExpandedFolders = {};
state.rawFilter = '*_ecgClean_raw.fif';
state.rawTreeDir = '';
state.matFiles = {};
state.lastStep6Mat = '';
state.isBusy = false;
state.configFile = spikescout_launcher_config_file();
state.config = load_spikescout_launcher_config(state.configFile);
state.figPosition = [0.08 0.10 0.84 0.76];

% Default trained model
% if exist('/data/MEG/Research/SpikeDetection/DL_model', 'dir')
%     modelGuess = dir('/data/MEG/Research/SpikeDetection/DL_model/Step5*.mat');
%     if ~isempty(modelGuess)
%         [~, idx] = max([modelGuess.datenum]);
%         state.modelFile = fullfile(modelGuess(idx).folder, modelGuess(idx).name);
%     end
% end
state.modelFile = '/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500/Step8_model_feedback_round03_human_autofb_clean_plus_background_combined_finetuned_SpikeScoutBundle.mat';
state.spikeTemplateFile = '/data/MEG/Research/SpikeDetection/DL_model/Step10_spike_wave_template_reviewed.mat';

if exist('/data/MEG/Research/SpikeDetection/DL_modeloutput/model_outputs_gt75_bp5_50_m250_p500', 'dir')
    state.outDir = '/data/MEG/Research/SpikeDetection/DL_modeloutput/test';
end

state = apply_spikescout_launcher_config_to_state(state);

figBg = [0.955 0.960 0.965];
textBg = figBg;
textColor = [0.15 0.15 0.15];
mutedText = [0.38 0.38 0.38];
accent = [0.00 0.30 0.48];
btnBg = [0.985 0.985 0.985];

fig = figure('Name',appTitle,'NumberTitle','off', ...
    'MenuBar','none','ToolBar','none','Units','normalized', ...
    'Position',state.figPosition,'Color',figBg, ...
    'CloseRequestFcn',@on_close);
try
    set(fig,'DefaultUicontrolFontName','Helvetica','DefaultUicontrolFontSize',9);
catch
end

% Header
uicontrol(fig,'Style','text','Units','normalized','Position',[0.025 0.945 0.20 0.035], ...
    'String',appTitle,'HorizontalAlignment','left','FontWeight','bold', ...
    'FontSize',14,'ForegroundColor',accent,'BackgroundColor',textBg);
uicontrol(fig,'Style','text','Units','normalized','Position',[0.360 0.948 0.58 0.026], ...
    'String','MEG spike detection and review','HorizontalAlignment','left', ...
    'ForegroundColor',mutedText,'BackgroundColor',textBg);

% Left column: files
uicontrol(fig,'Style','text','Units','normalized','Position',[0.025 0.895 0.30 0.026], ...
    'String','Files','HorizontalAlignment','left','FontWeight','bold','BackgroundColor',textBg,'ForegroundColor',textColor);
uicontrol(fig,'Style','text','Units','normalized','Position',[0.025 0.858 0.10 0.024], ...
    'String','Raw folder','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText);
rawDirEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.095 0.852 0.185 0.034], ...
    'String',state.rawDir,'HorizontalAlignment','left','Callback',@on_raw_dir_edit,'BackgroundColor','w');
uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.285 0.852 0.040 0.034], ...
    'String','...','Callback',@browse_raw_dir,'BackgroundColor',btnBg);
uicontrol(fig,'Style','text','Units','normalized','Position',[0.025 0.815 0.050 0.024], ...
    'String','Filter','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText);
rawFilterEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.075 0.811 0.250 0.034], ...
    'String',state.rawFilter,'HorizontalAlignment','left','Callback',@refresh_raw_list,'BackgroundColor','w', ...
    'TooltipString','Raw FIF filename filter. Separate multiple patterns with ; or ,. Example: *_ecgClean_raw.fif');
recursiveChk = uicontrol(fig,'Style','checkbox','Units','normalized','Position',[0.025 0.772 0.075 0.030], ...
    'String','Recursive','Value',1,'BackgroundColor',textBg,'Callback',@refresh_raw_list);
uicontrol(fig,'Style','text','Units','normalized','Position',[0.110 0.774 0.035 0.024], ...
    'String','View','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText);
rawViewPopup = uicontrol(fig,'Style','popupmenu','Units','normalized','Position',[0.145 0.771 0.070 0.032], ...
    'String',{'Folders','Flat'},'Value',1,'Callback',@refresh_raw_list,'BackgroundColor','w');
uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.222 0.771 0.050 0.032], ...
    'String','Refresh','Callback',@refresh_raw_list,'BackgroundColor',btnBg);
uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.278 0.771 0.047 0.032], ...
    'String','Clear','Callback',@clear_raw_selection,'BackgroundColor',btnBg);
rawList = uicontrol(fig,'Style','listbox','Units','normalized','Position',[0.025 0.490 0.300 0.270], ...
    'String',{'No raw files loaded'},'Min',0,'Max',2,'HorizontalAlignment','left','FontName','Consolas','Callback',@on_raw_select,'BackgroundColor','w');
rawInfo = uicontrol(fig,'Style','text','Units','normalized','Position',[0.025 0.462 0.300 0.023], ...
    'String','','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText);

uicontrol(fig,'Style','text','Units','normalized','Position',[0.025 0.440 0.160 0.026], ...
    'String','Candidate outputs','HorizontalAlignment','left','FontWeight','bold','BackgroundColor',textBg,'ForegroundColor',textColor);
matFilterEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.025 0.403 0.245 0.034], ...
    'String','*candidates*refined_full.mat','HorizontalAlignment','left','Callback',@refresh_mat_list,'BackgroundColor','w');
uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.275 0.403 0.050 0.034], ...
    'String','Find','Callback',@refresh_mat_list,'BackgroundColor',btnBg);
matList = uicontrol(fig,'Style','listbox','Units','normalized','Position',[0.025 0.145 0.300 0.250], ...
    'String',{'No MAT files loaded'},'Min',0,'Max',2,'FontName','Consolas','Callback',@on_mat_select,'BackgroundColor','w');
matInfo = uicontrol(fig,'Style','text','Units','normalized','Position',[0.025 0.115 0.300 0.023], ...
    'String','','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText);

% Right column: setup
uicontrol(fig,'Style','text','Units','normalized','Position',[0.360 0.895 0.580 0.026], ...
    'String','Run setup','HorizontalAlignment','left','FontWeight','bold','BackgroundColor',textBg,'ForegroundColor',textColor);
uicontrol(fig,'Style','text','Units','normalized','Position',[0.360 0.858 0.105 0.024], ...
    'String','Detector','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText);
detectorPopup = uicontrol(fig,'Style','popupmenu','Units','normalized','Position',[0.470 0.852 0.210 0.034], ...
    'String',{'DL model','Feature classifier','Classic detector'},'Value',1,'Callback',@on_detector_change,'BackgroundColor','w');
runnerEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.965 0.955 0.01 0.01], ...
    'String','Run_Model_On_One_Raw','Visible','off');

modelLabel = uicontrol(fig,'Style','text','Units','normalized','Position',[0.360 0.810 0.105 0.024], ...
    'String','Model','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText);
modelEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.470 0.804 0.425 0.034], ...
    'String',state.modelFile,'HorizontalAlignment','left','Callback',@on_model_edit,'BackgroundColor','w');
modelBrowseBtn = uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.902 0.804 0.055 0.034], ...
    'String','...','Callback',@browse_model,'BackgroundColor',btnBg);
templateLabel = uicontrol(fig,'Style','text','Units','normalized','Position',[0.360 0.766 0.105 0.024], ...
    'String','Template','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText);
templateEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.470 0.760 0.425 0.034], ...
    'String',state.spikeTemplateFile,'HorizontalAlignment','left','Callback',@on_template_edit,'BackgroundColor','w');
templateBrowseBtn = uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.902 0.760 0.055 0.034], ...
    'String','...','Callback',@browse_template,'BackgroundColor',btnBg);
uicontrol(fig,'Style','text','Units','normalized','Position',[0.360 0.722 0.105 0.024], ...
    'String','Output folder','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText);
outDirEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.470 0.716 0.425 0.034], ...
    'String',state.outDir,'HorizontalAlignment','left','Callback',@on_out_dir_edit,'BackgroundColor','w');
uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.902 0.716 0.055 0.034], ...
    'String','...','Callback',@browse_out_dir,'BackgroundColor',btnBg);

uicontrol(fig,'Style','text','Units','normalized','Position',[0.360 0.670 0.580 0.026], ...
    'String','Scan','HorizontalAlignment','left','FontWeight','bold','BackgroundColor',textBg,'ForegroundColor',textColor);
bpChk = uicontrol(fig,'Style','checkbox','Units','normalized','Position',[0.360 0.634 0.065 0.030], ...
    'String','Filter','Value',1,'BackgroundColor',textBg);
bpLowEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.432 0.632 0.050 0.032],'String','5','BackgroundColor','w');
uicontrol(fig,'Style','text','Units','normalized','Position',[0.488 0.636 0.020 0.024], ...
    'String','to','HorizontalAlignment','center','BackgroundColor',textBg,'ForegroundColor',mutedText);
bpHighEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.514 0.632 0.050 0.032],'String','50','BackgroundColor','w');
uicontrol(fig,'Style','text','Units','normalized','Position',[0.570 0.636 0.028 0.024], ...
    'String','Hz','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText);
reviewAfterChk = uicontrol(fig,'Style','checkbox','Units','normalized','Position',[0.625 0.634 0.150 0.030], ...
    'String','Open review','Value',0,'Visible','off','BackgroundColor',textBg);
stopOnErrorChk = uicontrol(fig,'Style','checkbox','Units','normalized','Position',[0.785 0.634 0.115 0.030], ...
    'String','Stop on error','Value',0,'BackgroundColor',textBg);

uicontrol(fig,'Style','text','Units','normalized','Position',[0.360 0.592 0.105 0.024], ...
    'String','Interval','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText);
startSecEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.470 0.588 0.075 0.032], ...
    'String','','HorizontalAlignment','left','TooltipString','Optional scan start time in seconds. Leave blank for start of file.','BackgroundColor','w');
uicontrol(fig,'Style','text','Units','normalized','Position',[0.552 0.592 0.020 0.024], ...
    'String','to','HorizontalAlignment','center','BackgroundColor',textBg,'ForegroundColor',mutedText);
endSecEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.578 0.588 0.075 0.032], ...
    'String','','HorizontalAlignment','left','TooltipString','Optional scan end time in seconds. Leave blank for end of file.','BackgroundColor','w');
intervalNote = uicontrol(fig,'Style','text','Units','normalized','Position',[0.662 0.592 0.160 0.024], ...
    'String','blank = full recording','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText);

uicontrol(fig,'Style','text','Units','normalized','Position',[0.360 0.540 0.580 0.026], ...
    'String','Detection','HorizontalAlignment','left','FontWeight','bold','BackgroundColor',textBg,'ForegroundColor',textColor);
dlPresetLabel = uicontrol(fig,'Style','text','Units','normalized','Position',[0.360 0.504 0.105 0.024], ...
    'String','Preset','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText);
dlPresetPopup = uicontrol(fig,'Style','popupmenu','Units','normalized','Position',[0.470 0.498 0.245 0.034], ...
    'String',{'Manual/current','Balanced','Faster/fewer','Sensitive/slower','Very sensitive'},'Value',2,'Callback',@on_dl_preset_change,'BackgroundColor','w');
eventTimingPopup = uicontrol(fig,'Style','popupmenu','Units','normalized','Position',[0.735 0.498 0.220 0.034], ...
    'String',{'Candidate time','GFP peak','Spike onset'},'Value',2,'BackgroundColor','w', ...
    'TooltipString',['Event timing used by review and EVE export. Spike onset first anchors to the GFP peak, ' ...
    'then searches backward on a signed topography-projected waveform.']);
probLabel = uicontrol(fig,'Style','text','Units','normalized','Position',[0.360 0.458 0.085 0.024], ...
    'String','Probability','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText);
thrEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.470 0.454 0.060 0.032],'String','0.75','BackgroundColor','w');
strideLabel = uicontrol(fig,'Style','text','Units','normalized','Position',[0.550 0.458 0.060 0.024], ...
    'String','Stride','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText);
strideEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.610 0.454 0.060 0.032],'String','0.025','BackgroundColor','w');
sepLabel = uicontrol(fig,'Style','text','Units','normalized','Position',[0.690 0.458 0.095 0.024], ...
    'String','Min sep','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText);
sepEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.765 0.454 0.060 0.032],'String','0.150','BackgroundColor','w');
batchLabel = uicontrol(fig,'Style','text','Units','normalized','Position',[0.845 0.458 0.050 0.024], ...
    'String','Batch','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText);
batchEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.895 0.454 0.060 0.032],'String','256','BackgroundColor','w');
classicZLabel = uicontrol(fig,'Style','text','Units','normalized','Position',[0.360 0.458 0.075 0.024], ...
    'String','Z','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText, ...
    'TooltipString','Classic detector z-threshold.');
classicZEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.432 0.454 0.055 0.032],'String','5','BackgroundColor','w');
classicSepLabel = uicontrol(fig,'Style','text','Units','normalized','Position',[0.505 0.458 0.070 0.024], ...
    'String','Min sep','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText, ...
    'TooltipString','Minimum interval between classic transient events, in seconds.');
classicSepEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.580 0.454 0.055 0.032],'String','0.200','BackgroundColor','w');
classicStatsWinLabel = uicontrol(fig,'Style','text','Units','normalized','Position',[0.655 0.458 0.075 0.024], ...
    'String','Stats s','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText, ...
    'TooltipString','Statistics window length for classic z-score normalization, in seconds.');
classicStatsWinEdit = uicontrol(fig,'Style','edit','Units','normalized','Position',[0.730 0.454 0.055 0.032],'String','2','BackgroundColor','w');
classicStatsTypeLabel = uicontrol(fig,'Style','text','Units','normalized','Position',[0.805 0.458 0.055 0.024], ...
    'String','Stats','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText, ...
    'TooltipString','Use global whole-recording statistics or local sliding-window statistics.');
classicStatsTypePopup = uicontrol(fig,'Style','popupmenu','Units','normalized','Position',[0.860 0.452 0.095 0.034], ...
    'String',{'global','local'},'Value',1,'BackgroundColor','w');
dlPresetNote = uicontrol(fig,'Style','text','Units','normalized','Position',[0.360 0.422 0.595 0.022], ...
    'String','','HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText,'FontSize',8);

modelControls = [modelLabel modelEdit modelBrowseBtn];
dlOnlyControls = [dlPresetLabel dlPresetPopup eventTimingPopup probLabel thrEdit strideLabel strideEdit sepLabel sepEdit batchLabel batchEdit];
classicOnlyControls = [classicZLabel classicZEdit classicSepLabel classicSepEdit classicStatsWinLabel classicStatsWinEdit classicStatsTypeLabel classicStatsTypePopup];

uicontrol(fig,'Style','text','Units','normalized','Position',[0.360 0.362 0.580 0.026], ...
    'String','Actions','HorizontalAlignment','left','FontWeight','bold','BackgroundColor',textBg,'ForegroundColor',textColor);
runReviewBtn = uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.360 0.318 0.165 0.040], ...
    'String','Run + review','FontWeight','bold','Callback',@(~,~)run_selected(true), ...
    'BackgroundColor',accent,'ForegroundColor','w');
runBtn = uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.535 0.318 0.100 0.040], ...
    'String','Run','Callback',@(~,~)run_selected(false),'BackgroundColor',btnBg);
reviewRawBtn = uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.645 0.318 0.145 0.040], ...
    'String','Open raw','Callback',@open_selected_raw_in_mbrowse,'BackgroundColor',btnBg);
reviewMatBtn = uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.800 0.318 0.155 0.040], ...
    'String','Review output','Callback',@review_selected_mat,'BackgroundColor',btnBg);
chooseMatBtn = uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.360 0.272 0.130 0.036], ...
    'String','Choose output...','Callback',@choose_and_review_mat,'BackgroundColor',btnBg);
refreshMatBtn = uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.500 0.272 0.080 0.036], ...
    'String','Refresh outputs','Callback',@refresh_mat_list,'BackgroundColor',btnBg);
openFolderBtn = uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.590 0.272 0.080 0.036], ...
    'String','Folder','Callback',@open_output_folder,'BackgroundColor',btnBg);
quickAutoEveBtn = uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.680 0.272 0.155 0.036], ...
    'String','Auto EVE...','Callback',@quick_export_selected_auto_spike, ...
    'TooltipString','Export .eve only: filters, timing, merge window, and event code. No MAT/CSV/XLSX sidecars.','BackgroundColor',btnBg);
exitBtn = uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[0.845 0.272 0.110 0.036], ...
    'String','Exit','Callback',@on_close,'BackgroundColor',btnBg);

uicontrol(fig,'Style','text','Units','normalized','Position',[0.360 0.216 0.580 0.026], ...
    'String','Status','HorizontalAlignment','left','FontWeight','bold','BackgroundColor',textBg,'ForegroundColor',textColor);
statusBox = uicontrol(fig,'Style','listbox','Units','normalized','Position',[0.360 0.080 0.595 0.128], ...
    'String',{'Ready.'},'FontName','Consolas','HorizontalAlignment','left','BackgroundColor','w');

helpText = 'Select raw FIF rows or folder headers, choose detector/settings, then run. Existing candidate MAT files can be reviewed from the output list.';
uicontrol(fig,'Style','text','Units','normalized','Position',[0.025 0.025 0.930 0.030], ...
    'String',helpText,'HorizontalAlignment','left','BackgroundColor',textBg,'ForegroundColor',mutedText);
apply_launcher_config_to_controls();
on_detector_change([],[]);
refresh_raw_list('quiet');
refresh_mat_list();
if isstruct(state.config) && ~isempty(fieldnames(state.config))
    append_log('Loaded settings from %s', state.configFile);
else
    append_log('Settings will be saved to %s', state.configFile);
end

    function on_close(~,~)
        save_current_config(true);
        close_spikescout_review_figures();
        if ~isempty(fig) && isgraphics(fig)
            delete(fig);
        end
    end

    function close_spikescout_review_figures()
        mainFigs = findall(groot, 'Type','figure', 'Tag','SpikeScoutReviewMain');
        for iFig = 1:numel(mainFigs)
            try
                if isgraphics(mainFigs(iFig))
                    close(mainFigs(iFig));
                end
            catch
                try
                    delete(mainFigs(iFig));
                catch
                end
            end
        end

        childTags = {'SpikeScoutReviewNavigator','SpikeScoutReviewProbability','SpikeScoutReviewBrowser'};
        for iTag = 1:numel(childTags)
            childFigs = findall(groot, 'Type','figure', 'Tag',childTags{iTag});
            for iFig = 1:numel(childFigs)
                try
                    if isgraphics(childFigs(iFig))
                        delete(childFigs(iFig));
                    end
                catch
                end
            end
        end
    end

    function set_busy(tf)
        state.isBusy = logical(tf);
        en = 'on';
        if state.isBusy, en = 'off'; end
        set([runBtn runReviewBtn reviewRawBtn reviewMatBtn chooseMatBtn refreshMatBtn openFolderBtn quickAutoEveBtn exitBtn templateBrowseBtn],'Enable',en);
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

    function h = open_progress_bar(titleText, messageText)
        h = [];
        try
            h = waitbar(0, messageText, 'Name', titleText, ...
                'WindowStyle','modal', 'NumberTitle','off');
        catch
            % The Status panel remains available if a waitbar cannot open.
        end
    end

    function update_progress_bar(h, fraction, messageText)
        fraction = max(0, min(1, double(fraction)));
        try
            if ~isempty(h) && ishandle(h)
                waitbar(fraction, h, messageText);
                drawnow limitrate;
            end
        catch
        end
    end

    function update_file_progress(h, fileIndex, nFiles, fileFraction, stageText, fileLabel)
        if nargin < 6 || isempty(fileLabel), fileLabel = 'selected file'; end
        if nargin < 5 || isempty(stageText), stageText = 'Working...'; end
        fileFraction = max(0, min(1, double(fileFraction)));
        totalFraction = ((double(fileIndex)-1) + fileFraction) ./ max(1, double(nFiles));
        messageText = sprintf('[%d/%d] %s\n%s', fileIndex, nFiles, fileLabel, stageText);
        update_progress_bar(h, totalFraction, messageText);
    end

    function close_progress_bar(h)
        try
            if ~isempty(h) && ishandle(h), delete(h); end
        catch
        end
    end

    function show_operation_result(titleText, messageText, kind)
        if nargin < 3, kind = 'success'; end
        try
            switch lower(kind)
                case 'error'
                    errordlg(messageText, titleText, 'modal');
                case 'warning'
                    warndlg(messageText, titleText, 'modal');
                otherwise
                    msgbox(messageText, titleText, 'none', 'modal');
            end
        catch
            append_log('%s', messageText);
        end
    end

    function apply_launcher_config_to_controls()
        cfg = state.config;
        if ~isstruct(cfg) || isempty(fieldnames(cfg))
            return;
        end
        set_edit_from_config(rawDirEdit, 'rawDir');
        set_edit_from_config(outDirEdit, 'outDir');
        set_edit_from_config(modelEdit, 'modelFile');
        set_edit_from_config(templateEdit, 'spikeTemplateFile');
        set_edit_from_config(matFilterEdit, 'matFilter');
        set_edit_from_config(rawFilterEdit, 'rawFilter');
        set_checkbox_from_config(recursiveChk, 'recursive');
        set_checkbox_from_config(bpChk, 'useBandpass');
        set_checkbox_from_config(reviewAfterChk, 'reviewAfter');
        set_checkbox_from_config(stopOnErrorChk, 'stopOnError');
        if isfield(cfg, 'eventTimingMode') && ~isempty(cfg.eventTimingMode)
            savedTimingMode = lower(strtrim(char(string(cfg.eventTimingMode))));
            if contains(savedTimingMode, 'onset')
                set(eventTimingPopup, 'Value', 3);
            elseif contains(savedTimingMode, 'gfp')
                set(eventTimingPopup, 'Value', 2);
            else
                set(eventTimingPopup, 'Value', 1);
            end
        elseif isfield(cfg, 'snapGfpPeak') && ~isempty(cfg.snapGfpPeak)
            if logical(cfg.snapGfpPeak)
                set(eventTimingPopup, 'Value', 2);
            else
                set(eventTimingPopup, 'Value', 1);
            end
        end
        set_popup_from_config(rawViewPopup, 'rawViewMode');
        if isfield(cfg, 'detectorMode')
            savedMode = lower(strtrim(char(string(cfg.detectorMode))));
            if strcmp(savedMode, 'classic')
                set(detectorPopup, 'Value', 3);
            elseif strcmp(savedMode, 'feature')
                set(detectorPopup, 'Value', 2);
            else
                set(detectorPopup, 'Value', 1);
            end
        end
        set_popup_from_config(dlPresetPopup, 'dlPreset');
        set_edit_from_config(bpLowEdit, 'bpLow');
        set_edit_from_config(bpHighEdit, 'bpHigh');
        set_edit_from_config(startSecEdit, 'tStartSec');
        set_edit_from_config(endSecEdit, 'tEndSec');
        set_edit_from_config(thrEdit, 'probThreshold');
        set_edit_from_config(strideEdit, 'scanStrideSec');
        set_edit_from_config(sepEdit, 'minSeparationSec');
        set_edit_from_config(batchEdit, 'miniBatchSize');
        set_edit_from_config(classicZEdit, 'classicZThresh');
        set_edit_from_config(classicSepEdit, 'classicMinIntervalSec');
        set_edit_from_config(classicStatsWinEdit, 'classicStatsWinSec');
        set_popup_from_config(classicStatsTypePopup, 'classicStatsWinType');
        state.rawDir = strtrim(get(rawDirEdit, 'String'));
        state.outDir = strtrim(get(outDirEdit, 'String'));
        state.modelFile = strtrim(get(modelEdit, 'String'));
        state.spikeTemplateFile = strtrim(get(templateEdit, 'String'));
        state.rawFilter = strtrim(get(rawFilterEdit, 'String'));
    end

    function set_edit_from_config(h, fieldName)
        cfg = state.config;
        if isfield(cfg, fieldName) && ~isempty(cfg.(fieldName))
            set(h, 'String', char(string(cfg.(fieldName))));
        end
    end

    function set_checkbox_from_config(h, fieldName)
        cfg = state.config;
        if isfield(cfg, fieldName) && ~isempty(cfg.(fieldName))
            set(h, 'Value', double(logical(cfg.(fieldName))));
        end
    end

    function set_popup_from_config(h, fieldName)
        cfg = state.config;
        if ~isfield(cfg, fieldName) || isempty(cfg.(fieldName))
            return;
        end
        names = get(h, 'String');
        if ischar(names), names = cellstr(names); end
        hit = find(strcmpi(names, char(string(cfg.(fieldName)))), 1, 'first');
        if ~isempty(hit), set(h, 'Value', hit); end
    end

    function cfg = collect_launcher_config()
        cfg = struct();
        cfg.appVersion = appVersion;
        cfg.savedAt = datestr(now, 31);
        cfg.rawDir = strtrim(get(rawDirEdit, 'String'));
        cfg.outDir = strtrim(get(outDirEdit, 'String'));
        cfg.modelFile = strtrim(get(modelEdit, 'String'));
        cfg.spikeTemplateFile = strtrim(get(templateEdit, 'String'));
        cfg.matFilter = strtrim(get(matFilterEdit, 'String'));
        cfg.rawFilter = strtrim(get(rawFilterEdit, 'String'));
        cfg.detectorMode = selected_detector_mode();
        cfg.recursive = get(recursiveChk, 'Value') ~= 0;
        rawViewNames = get(rawViewPopup, 'String'); if ischar(rawViewNames), rawViewNames = cellstr(rawViewNames); end
        cfg.rawViewMode = rawViewNames{get(rawViewPopup, 'Value')};
        cfg.useBandpass = get(bpChk, 'Value') ~= 0;
        cfg.bpLow = strtrim(get(bpLowEdit, 'String'));
        cfg.bpHigh = strtrim(get(bpHighEdit, 'String'));
        cfg.tStartSec = strtrim(get(startSecEdit, 'String'));
        cfg.tEndSec = strtrim(get(endSecEdit, 'String'));
        cfg.reviewAfter = get(reviewAfterChk, 'Value') ~= 0;
        cfg.stopOnError = get(stopOnErrorChk, 'Value') ~= 0;
        cfg.dlPreset = get_selected_dl_preset_name();
        cfg.eventTimingMode = get_selected_event_timing_mode();
        cfg.snapGfpPeak = ~strcmp(cfg.eventTimingMode, 'candidate'); % backward compatibility
        cfg.probThreshold = strtrim(get(thrEdit, 'String'));
        cfg.scanStrideSec = strtrim(get(strideEdit, 'String'));
        cfg.minSeparationSec = strtrim(get(sepEdit, 'String'));
        cfg.miniBatchSize = strtrim(get(batchEdit, 'String'));
        cfg.classicZThresh = strtrim(get(classicZEdit, 'String'));
        cfg.classicMinIntervalSec = strtrim(get(classicSepEdit, 'String'));
        cfg.classicStatsWinSec = strtrim(get(classicStatsWinEdit, 'String'));
        classicStatsTypeNames = get(classicStatsTypePopup, 'String'); if ischar(classicStatsTypeNames), classicStatsTypeNames = cellstr(classicStatsTypeNames); end
        cfg.classicStatsWinType = classicStatsTypeNames{get(classicStatsTypePopup, 'Value')};
        try, cfg.figurePosition = get(fig, 'Position'); catch, end
    end

    function save_current_config(quiet)
        if nargin < 1, quiet = false; end
        cfg = collect_launcher_config();
        try
            configDir = fileparts(state.configFile);
            if exist(configDir, 'dir') ~= 7, mkdir(configDir); end
            save(state.configFile, 'cfg');
            state.config = cfg;
            if ~quiet, append_log('Saved settings to %s', state.configFile); end
        catch ME
            if ~quiet, append_log('Could not save settings: %s', ME.message); end
        end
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

    function on_template_edit(~,~)
        state.spikeTemplateFile = strtrim(get(templateEdit,'String'));
    end

    function mode = selected_detector_mode()
        v = get(detectorPopup,'Value');
        if v == 2
            mode = 'feature';
        elseif v == 3
            mode = 'classic';
        else
            mode = 'dl';
        end
    end

    function runnerName = available_classic_runner_name()
        runnerName = 'Run_Classic_Spike_Detector_On_One_Raw';
        if ~isdeployed && exist(runnerName,'file') ~= 2 && exist('Step6_Run_Classic_Spike_Detector_On_One_Raw','file') == 2
            runnerName = 'Step6_Run_Classic_Spike_Detector_On_One_Raw';
        end
    end

    function on_detector_change(~,~)
        mode = selected_detector_mode();
        switch mode
            case 'classic'
                set(runnerEdit,'String',available_classic_runner_name());
                set(modelControls,'Visible','off');
                set(dlOnlyControls,'Visible','off');
                set(classicOnlyControls,'Visible','on');
                set(dlPresetNote,'String','Classic detector: thresholded transient peaks with minimum separation.');
            case 'feature'
                set(runnerEdit,'String','Run_Feature_Classifier_On_One_Raw');
                set(modelLabel,'String','Feature model');
                set(modelControls,'Visible','on');
                set(dlOnlyControls,'Visible','on');
                set(classicOnlyControls,'Visible','off');
                update_dl_preset_note();
            otherwise
                set(runnerEdit,'String','Run_Model_On_One_Raw');
                set(modelLabel,'String','DL model');
                set(modelControls,'Visible','on');
                set(dlOnlyControls,'Visible','on');
                set(classicOnlyControls,'Visible','off');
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
        if strcmp(selected_detector_mode(), 'feature')
            msg = ['Feature classifier: ' msg];
        elseif strcmp(selected_detector_mode(), 'dl')
            msg = ['DL model: ' msg];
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
        d = uigetdir(state.outDir,'Choose output folder');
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

    function browse_template(~,~)
        startDir = pwd;
        if ~isempty(state.spikeTemplateFile) && exist(fileparts(state.spikeTemplateFile),'dir') == 7
            startDir = fileparts(state.spikeTemplateFile);
        elseif ~isempty(state.modelFile) && exist(fileparts(state.modelFile),'dir') == 7
            startDir = fileparts(state.modelFile);
        end
        [f,d] = uigetfile({'*.mat','MAT files (*.mat)'},'Choose spike template MAT',startDir);
        if isequal(f,0), return; end
        state.spikeTemplateFile = fullfile(d,f);
        set(templateEdit,'String',state.spikeTemplateFile);
    end

    function refresh_raw_list(varargin)
        quiet = nargin >= 1 && ischar(varargin{1}) && strcmpi(varargin{1},'quiet');
        state.rawDir = strtrim(get(rawDirEdit,'String'));
        if exist(state.rawDir,'dir') ~= 7
            state.rawFiles = {};
            state.rawListFiles = {};
            state.rawListIsFile = [];
            state.rawListFolderKeys = {};
            state.rawFileFolderKeys = {};
            set(rawList,'String',{'Raw folder not found'},'Value',1);
            set(rawInfo,'String','0 files');
            if ~quiet, append_log('Raw folder not found: %s',state.rawDir); end
            return;
        end
        useRecursive = get(recursiveChk,'Value') ~= 0;
        viewLabels = get(rawViewPopup,'String');
        viewMode = viewLabels{get(rawViewPopup,'Value')};
        rawPatterns = parse_file_patterns(get(rawFilterEdit,'String'), {'*.fif','*.fif.gz'});
        state.rawFiles = find_files(state.rawDir,rawPatterns,useRecursive);
        state.rawFileFolderKeys = raw_file_folder_keys(state.rawFiles,state.rawDir);
        folderKeys = raw_unique_cell_stable(state.rawFileFolderKeys);
        if ~strcmp(state.rawTreeDir,state.rawDir)
            state.rawExpandedFolders = {};
            state.rawTreeDir = state.rawDir;
        else
            state.rawExpandedFolders = raw_intersect_cell_stable(state.rawExpandedFolders,folderKeys);
        end
        [labels, state.rawListFiles, state.rawListIsFile, state.rawListFolderKeys] = make_raw_browser_labels(state.rawFiles,state.rawDir,viewMode,state.rawExpandedFolders);
        if isempty(labels)
            labels = {sprintf('No raw files match: %s', strtrim(get(rawFilterEdit,'String')))};
            state.rawListFiles = {''};
            state.rawListIsFile = false;
            state.rawListFolderKeys = {''};
        end
        firstFileRow = find(state.rawListIsFile,1,'first');
        if isempty(firstFileRow), firstFileRow = min(1,numel(labels)); end
        set(rawList,'String',labels,'Value',firstFileRow);
        set(rawInfo,'String',sprintf('%d raw files | %s',numel(state.rawFiles),strtrim(get(rawFilterEdit,'String'))));
        if ~quiet, append_log('Loaded %d raw files from %s using filter %s',numel(state.rawFiles),state.rawDir,strtrim(get(rawFilterEdit,'String'))); end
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
        if isempty(labels), labels = {'No matching candidate files found'}; end
        set(matList,'String',labels,'Value',min(1,numel(labels)));
        set(matInfo,'String',sprintf('%d MAT files',numel(state.matFiles)));
    end

    function clear_raw_selection(~,~)
        if isempty(state.rawFiles), return; end
        set(rawList,'Value',[]);
        set(rawInfo,'String',sprintf('%d raw files | %s',numel(state.rawFiles),strtrim(get(rawFilterEdit,'String'))));
    end

    function on_raw_select(~,~)
        rows = get(rawList,'Value');
        folderRows = selected_raw_folder_rows(rows);
        if ~isempty(folderRows)
            folderRow = folderRows(1);
            key = state.rawListFolderKeys{folderRow};
            toggle_raw_folder(key);
            refresh_raw_list('quiet');
            listStrings = get(rawList,'String');
            if ischar(listStrings), nRows = 1; else, nRows = numel(listStrings); end
            set(rawList,'Value',min(folderRow,nRows));
            set(rawInfo,'String',sprintf('%d raw files | %s',numel(state.rawFiles),strtrim(get(rawFilterEdit,'String'))));
            append_log('%s folder: %s',raw_folder_open_state_label(key),raw_folder_display_label(key,state.rawDir));
            return;
        end
        idx = selected_raw_indices();
        if isempty(state.rawFiles) || isempty(idx), return; end
        set(rawInfo,'String',sprintf('%d raw files | %d selected',numel(state.rawFiles),numel(idx)));
        append_log('Selected %d raw file(s).',numel(idx));
    end

    function folderRows = selected_raw_folder_rows(rows)
        folderRows = [];
        if isempty(rows) || isempty(state.rawListIsFile), return; end
        rows = rows(rows >= 1 & rows <= numel(state.rawListIsFile));
        for rr = rows(:)'
            if ~state.rawListIsFile(rr)
                folderRows(end+1) = rr; %#ok<AGROW>
            end
        end
    end

    function toggle_raw_folder(key)
        hit = find(strcmp(state.rawExpandedFolders,key),1,'first');
        if isempty(hit)
            state.rawExpandedFolders{end+1,1} = key;
        else
            state.rawExpandedFolders(hit) = [];
        end
    end

    function label = raw_folder_open_state_label(key)
        if any(strcmp(state.rawExpandedFolders,key))
            label = 'Expanded';
        else
            label = 'Collapsed';
        end
    end

    function idx = selected_raw_indices()
        idx = [];
        rows = get(rawList,'Value');
        if isempty(state.rawFiles) || isempty(rows) || isempty(state.rawListFiles)
            return;
        end
        rows = rows(rows >= 1 & rows <= numel(state.rawListFiles));
        for rr = rows(:)'
            if rr <= numel(state.rawListIsFile) && state.rawListIsFile(rr)
                hit = find(strcmp(state.rawFiles,state.rawListFiles{rr}),1,'first');
                if ~isempty(hit), idx(end+1) = hit; end %#ok<AGROW>
            elseif rr <= numel(state.rawListFolderKeys)
                key = state.rawListFolderKeys{rr};
                hits = find(strcmp(state.rawFileFolderKeys,key));
                idx = [idx hits(:)']; %#ok<AGROW>
            end
        end
        idx = unique(idx,'stable');
    end

    function on_mat_select(~,~)
        idx = get(matList,'Value');
        if isempty(state.matFiles) || isempty(idx) || max(idx) > numel(state.matFiles), return; end
        append_log('Selected %d candidate file(s).',numel(idx));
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
        state.spikeTemplateFile = strtrim(get(templateEdit,'String'));
        state.outDir = strtrim(get(outDirEdit,'String'));
        if exist(state.outDir,'dir') ~= 7, mkdir(state.outDir); end

        bpLow = read_number(bpLowEdit,'Filter low');
        bpHigh = read_number(bpHighEdit,'Filter high');
        if get(bpChk,'Value') ~= 0 && bpLow >= bpHigh
            error('Filter low must be less than high.');
        end

        optsRun = struct();
        optsRun.detectorMode = lower(strtrim(runMode));
        optsRun.modelFile = state.modelFile;
        optsRun.spikeTemplateFile = state.spikeTemplateFile;
        optsRun.useSpikeWaveTemplate = ~isempty(state.spikeTemplateFile);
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
                statsWinSec = read_number(classicStatsWinEdit,'Classic stats window');
                if statsWinSec <= 0, error('Classic stats window must be positive.'); end
                classicStatsTypeNames = get(classicStatsTypePopup,'String'); if ischar(classicStatsTypeNames), classicStatsTypeNames = cellstr(classicStatsTypeNames); end
                classicStatsWinType = lower(strtrim(classicStatsTypeNames{get(classicStatsTypePopup,'Value')}));
                optsRun.probThreshold = zThresh;        % reused for classic-detector logging
                optsRun.classicZThresh = zThresh;
                optsRun.classicMinIntervalSec = minSeparationSec;
                optsRun.classicSpikeBand = [bpLow bpHigh];
                optsRun.classicStatsWinSec = statsWinSec;
                optsRun.classicStatsWinType = classicStatsWinType;
                optsRun.scanStrideSec = nan;
                optsRun.minSeparationSec = minSeparationSec;
                optsRun.miniBatchSize = 1;

            otherwise
                probThreshold = read_number(thrEdit,'Probability threshold');
                scanStrideSec = read_number(strideEdit,'Scan stride');
                minSeparationSec = read_number(sepEdit,'Minimum separation');
                miniBatchSize = round(read_number(batchEdit,'Batch size'));
                if isempty(state.modelFile) || exist(state.modelFile,'file') ~= 2
                    error('Model file does not exist:\n%s',state.modelFile);
                end
                modelInfo = whos('-file', state.modelFile);
                modelVariables = {modelInfo.name};
                if strcmpi(runMode, 'feature') && ~ismember('featureModel', modelVariables)
                    error(['Feature classifier is selected, but this is not a feature-classifier model:\n%s\n\n' ...
                        'Choose SpikeScout_FeatureClassifier_SpikeScoutBundle.mat. ' ...
                        'A reviewer or weak-label DL bundle cannot be used in Feature classifier mode.'], ...
                        state.modelFile);
                elseif strcmpi(runMode, 'dl') && ...
                        ~any(ismember({'bestNet','net','netFinal'}, modelVariables))
                    error(['DL model is selected, but this MAT does not contain bestNet, net, or netFinal:\n%s'], ...
                        state.modelFile);
                end
                if miniBatchSize < 1, error('Batch size must be positive.'); end
                optsRun.probThreshold = probThreshold;
                optsRun.scanStrideSec = scanStrideSec;
                optsRun.minSeparationSec = minSeparationSec;
                optsRun.miniBatchSize = miniBatchSize;
                optsRun.dlPreset = get_selected_dl_preset_name();
                optsRun.scanPreset = optsRun.dlPreset;
                optsRun.eventTimingMode = get_selected_event_timing_mode();
                optsRun.refineToGfpPeak = ~strcmp(optsRun.eventTimingMode, 'candidate');
                optsRun.useRefinedTimeForEvent = optsRun.refineToGfpPeak;
                optsRun.refineWinSec = 0.150;
                optsRun.refineMetric = 'global_gfp';
        end
    end
    function reviewOpts = read_review_options()
        state.spikeTemplateFile = strtrim(get(templateEdit,'String'));
        reviewOpts = struct();
        reviewOpts.spikeTemplateFile = state.spikeTemplateFile;
        reviewOpts.useSpikeWaveTemplate = ~isempty(state.spikeTemplateFile);
        reviewOpts.eventTimingModeDefault = get_selected_event_timing_mode();
        reviewOpts.snapToGfpPeakDefault = ~strcmp(reviewOpts.eventTimingModeDefault, 'candidate');
    end

    function mode = get_selected_event_timing_mode()
        names = get(eventTimingPopup, 'String');
        if ischar(names), names = cellstr(names); end
        selected = lower(strtrim(char(string(names{get(eventTimingPopup, 'Value')}))));
        if contains(selected, 'onset')
            mode = 'spike_onset';
        elseif contains(selected, 'gfp')
            mode = 'gfp_peak';
        else
            mode = 'candidate';
        end
    end

    function val = read_number(h,label)
        val = str2double(strtrim(get(h,'String')));
        if ~isfinite(val), error('%s must be numeric.',label); end
    end

    function run_selected(forceReview, runMode)
        if nargin < 2 || isempty(runMode), runMode = selected_detector_mode(); end
        if state.isBusy, return; end
        idx = selected_raw_indices();
        if isempty(state.rawFiles) || isempty(idx)
            append_log('No raw file selected.');
            return;
        end
        switch lower(runMode)
            case 'classic'
                runnerName = 'Run_Classic_Spike_Detector_On_One_Raw';
                detectorLabel = 'classic';
            case 'feature'
                runnerName = 'Run_Feature_Classifier_On_One_Raw';
                detectorLabel = 'feature classifier';
            otherwise
                runnerName = 'Run_Model_On_One_Raw';
                detectorLabel = 'DL';
        end
        set(runnerEdit,'String',runnerName);
        % The button is authoritative: Run never opens the reviewer, while
        % Run + review does. The legacy checkbox is retained invisibly only
        % so older saved launcher configurations remain loadable.
        openReview = logical(forceReview);
        stopOnError = get(stopOnErrorChk,'Value') ~= 0;
        nSucceeded = 0;
        nFailed = 0;
        runStopped = false;
        stopMessage = '';
        progressHandle = open_progress_bar('SpikeScout detection', 'Preparing detector...');
        cleanupProgress = onCleanup(@() close_progress_bar(progressHandle)); %#ok<NASGU>
        set_busy(true);
        try
            optsRun = read_run_options(runMode);
            save_current_config(true);
            append_log('Starting %s detection for %d selected raw file(s).',detectorLabel,numel(idx));
            if isfinite(optsRun.tStartSec) || isfinite(optsRun.tEndSec)
                append_log('Interval scan: %.3f-%.3f sec', optsRun.tStartSec, optsRun.tEndSec);
            end
            if isfield(optsRun, 'eventTimingMode') && strcmp(optsRun.eventTimingMode, 'spike_onset')
                append_log('Event timing: spike onset (GFP anchor, onset estimated during review/export).');
            elseif isfield(optsRun,'refineToGfpPeak') && optsRun.refineToGfpPeak
                append_log('Event timing: GFP peak (win +/- %.3f s).', optsRun.refineWinSec);
            else
                append_log('Event timing: original candidate time.');
            end
            for kk = 1:numel(idx)
                rawFile = state.rawFiles{idx(kk)};
                rawLabel = file_name_only(rawFile);
                update_file_progress(progressHandle, kk, numel(idx), 0, 'Starting...', rawLabel);
                if is_model_runner(runnerName)
                    optsRun.progressCallback = @(fraction,message) update_file_progress( ...
                        progressHandle, kk, numel(idx), fraction, message, rawLabel);
                elseif isfield(optsRun, 'progressCallback')
                    optsRun = rmfield(optsRun, 'progressCallback');
                end
                try
                    append_log('[%d/%d] Running %s: %s',kk,numel(idx),detectorLabel,rawLabel);
                    optsRun.rawFile = rawFile;
                    step6Mat = run_step6_runner(runnerName,rawFile,state.modelFile,state.outDir,optsRun);
                    if isempty(step6Mat), step6Mat = find_newest_step6_output(rawFile,state.outDir); end
                    if isempty(step6Mat) || exist(step6Mat,'file') ~= 2
                        error('Could not identify candidate output MAT for %s.',rawFile);
                    end
                    nCandidates = validate_step6_mat(step6Mat);
                    state.lastStep6Mat = step6Mat;
                    append_log('Saved/selected candidate file: %s',file_name_only(step6Mat));
                    nSucceeded = nSucceeded + 1;
                    update_file_progress(progressHandle, kk, numel(idx), 1, ...
                        sprintf('Complete: %d candidate(s)', nCandidates), rawLabel);
                    refresh_mat_list();
                    select_mat_in_list(step6Mat);
                    if openReview
                        if nCandidates > 0
                            open_step7a_review(step6Mat, read_review_options());
                        else
                            append_log('No candidates detected; reviewer not opened.');
                        end
                    end
                catch ME
                    nFailed = nFailed + 1;
                    append_log('ERROR for %s: %s',file_name_only(rawFile),ME.message);
                    if stopOnError, rethrow(ME); end
                end
            end
            append_log('Run complete: %d succeeded, %d failed.', nSucceeded, nFailed);
        catch ME
            runStopped = true;
            stopMessage = ME.message;
            append_log('Run stopped: %s',ME.message);
        end
        close_progress_bar(progressHandle);
        set_busy(false);
        if runStopped
            show_operation_result('SpikeScout run stopped', ...
                sprintf('The run stopped before completion.\n\n%s', stopMessage), 'error');
        elseif nFailed > 0
            show_operation_result('SpikeScout run completed with errors', ...
                sprintf('%d file(s) completed successfully.\n%d file(s) failed.\n\nSee the Status panel for details.', ...
                nSucceeded, nFailed), 'warning');
        else
            show_operation_result('SpikeScout run complete', ...
                sprintf('%d file(s) completed successfully.\n\nOutput folder:\n%s', ...
                nSucceeded, state.outDir), 'success');
        end
    end
    function open_selected_raw_in_mbrowse(~,~)
        idx = selected_raw_indices();
        if isempty(state.rawFiles) || isempty(idx)
            append_log('Select one raw file first.'); return;
        end
        rawFile = state.rawFiles{idx(1)};
        if exist(rawFile,'file') ~= 2
            append_log('Raw FIF file not found: %s', rawFile); return;
        end
        launch_mbrowse_for_raw(rawFile);
    end

    function launch_mbrowse_for_raw(rawFile)
        append_log('Launching mbrowse for raw FIF: %s', rawFile);
        drawnow;
        safeRaw = strrep(rawFile, '"', '\"');
        logFile = fullfile(tempdir, 'spikescout_mbrowse_launch.log');
        safeLog = strrep(logFile, '"', '\"');
        if ispc
            append_log('mbrowse launch is configured for the Linux MEG server. Raw FIF: %s', rawFile);
            return;
        end
        cmd = sprintf('bash -lc ''nohup mbrowse "%s" > "%s" 2>&1 < /dev/null &''', safeRaw, safeLog);
        [status, msg] = system(cmd);
        if status ~= 0
            append_log('Could not launch mbrowse: %s', msg);
            append_log('Command: %s', cmd);
        else
            append_log('mbrowse launch requested. Log: %s', logFile);
        end
    end

    function review_selected_mat(~,~)
        if state.isBusy, return; end
        idx = get(matList,'Value');
        if isempty(state.matFiles) || isempty(idx) || max(idx) > numel(state.matFiles)
            append_log('No candidate output selected.'); return;
        end
        idx = idx(idx >= 1 & idx <= numel(state.matFiles));
        save_current_config(true);
        set_busy(true);
        cleanupBusy = onCleanup(@() set_busy(false)); %#ok<NASGU>
        reviewOpts = read_review_options();
        nSkippedEmpty = 0;
        for kk = 1:numel(idx)
            didOpen = launch_review_with_progress(state.matFiles{idx(kk)}, reviewOpts, kk, numel(idx));
            nSkippedEmpty = nSkippedEmpty + double(~didOpen);
        end
        if nSkippedEmpty > 0
            append_log('Review output: skipped %d empty candidate file(s); no events passed the detector threshold.', ...
                nSkippedEmpty);
        end
        clear cleanupBusy;
        set_busy(false);
    end

    function choose_and_review_mat(~,~)
        if state.isBusy, return; end
        [f,d] = uigetfile({'*.mat','MAT files (*.mat)'},'Choose SpikeScout candidate file',state.outDir);
        if isequal(f,0), return; end
        save_current_config(true);
        set_busy(true);
        cleanupBusy = onCleanup(@() set_busy(false)); %#ok<NASGU>
        didOpen = launch_review_with_progress(fullfile(d,f), read_review_options(), 1, 1);
        if ~didOpen
            append_log('Review output was not opened because the selected file contains no candidates.');
        end
        clear cleanupBusy;
        set_busy(false);
    end

    function didOpen = launch_review_with_progress(step6Mat, reviewOpts, fileIndex, nFiles)
        didOpen = false;
        [~, reviewBase, reviewExt] = fileparts(step6Mat);
        reviewLabel = [reviewBase reviewExt];
        progressHandle = open_progress_bar('SpikeScout review', 'Preparing review output...');
        cleanupProgress = onCleanup(@() close_progress_bar(progressHandle)); %#ok<NASGU>
        append_log('[%d/%d] Opening review output: %s', fileIndex, nFiles, reviewLabel);
        update_file_progress(progressHandle, fileIndex, nFiles, 0.01, ...
            'Validating candidate output...', reviewLabel);
        nCandidates = validate_step6_mat(step6Mat);
        if nCandidates == 0
            update_file_progress(progressHandle, fileIndex, nFiles, 1, ...
                'No candidates passed the detector threshold; review skipped.', reviewLabel);
            append_log('[%d/%d] No candidates to review; skipped: %s', ...
                fileIndex, nFiles, reviewLabel);
            return;
        end
        append_log('[%d/%d] Candidate output contains %d event(s).', ...
            fileIndex, nFiles, nCandidates);
        reviewOpts.progressCallback = @(fraction,message) update_review_startup_progress( ...
            progressHandle, fileIndex, nFiles, fraction, message, reviewLabel);
        open_step7a_review(step6Mat, reviewOpts);
        didOpen = true;
        close_progress_bar(progressHandle);
        append_log('[%d/%d] Review closed: %s', fileIndex, nFiles, reviewLabel);
    end

    function update_review_startup_progress(h, fileIndex, nFiles, fraction, messageText, fileLabel)
        if nargin < 6 || isempty(fileLabel), fileLabel = 'selected output'; end
        if nargin < 5 || isempty(messageText), messageText = 'Opening review...'; end
        update_file_progress(h, fileIndex, nFiles, fraction, messageText, fileLabel);
        if double(fraction) >= 1
            close_progress_bar(h);
        end
    end

    function quick_export_selected_auto_spike(~,~)
        if state.isBusy, return; end
        idx = get(matList,'Value');
        files = {};
        if ~isempty(state.matFiles) && ~isempty(idx)
            idx = idx(idx >= 1 & idx <= numel(state.matFiles));
            files = state.matFiles(idx);
        end
        if isempty(files) && ~isempty(state.lastStep6Mat) && exist(state.lastStep6Mat,'file') == 2
            files = {state.lastStep6Mat};
        end
        if isempty(files)
            append_log('Select one or more candidate output MAT files first.');
            return;
        end

        save_current_config(true);
        state.spikeTemplateFile = strtrim(get(templateEdit,'String'));

        exportOpts = quick_auto_eve_default_options();
        exportOpts.spikeTemplateFile = state.spikeTemplateFile;
        exportOpts.useSpikeWaveTemplate = ~isempty(state.spikeTemplateFile);
        exportOpts.eventTimingMode = get_selected_event_timing_mode();
        exportOpts = quick_auto_eve_load_review_settings(files{1}, exportOpts);
        if ~isempty(exportOpts.settingsSource)
            append_log('Quick EVE settings loaded from saved review: %s', exportOpts.settingsSource);
        end

        [exportOpts, doExport] = quick_auto_eve_options_dialog(exportOpts);
        if ~doExport
            append_log('Quick auto EVE canceled.');
            return;
        end

        set_busy(true);
        cleanupQuickAuto = onCleanup(@() set_busy(false)); %#ok<NASGU>
        append_log('Quick auto EVE: %s', quick_auto_eve_filter_summary(exportOpts));

        nSucceeded = 0;
        nFailed = 0;
        exportedFiles = cell(0,1);
        progressHandle = open_progress_bar('SpikeScout EVE export', 'Preparing export...');
        cleanupProgress = onCleanup(@() close_progress_bar(progressHandle)); %#ok<NASGU>

        for kk = 1:numel(files)
            candFile = files{kk};
            candLabel = file_name_only(candFile);
            update_file_progress(progressHandle, kk, numel(files), 0, ...
                'Applying filters and writing EVE...', candLabel);
            try
                append_log('[%d/%d] Quick exporting auto-spike: %s', kk, numel(files), candLabel);
                fileExportOpts = exportOpts;
                fileExportOpts.progressCallback = @(fraction,msg) update_file_progress( ...
                    progressHandle, kk, numel(files), fraction, msg, candLabel);
                [eveFile, stats] = quick_export_auto_spike_eve_from_candidate(candFile, fileExportOpts);
                nSucceeded = nSucceeded + 1;
                exportedFiles{end+1,1} = eveFile; %#ok<AGROW>
                append_log('Saved quick auto EVE: %s (%d pass, %d exported after merge).', ...
                    file_name_only(eveFile), stats.nPass, stats.nExport);
                append_log('Timing: %s | source: %s', stats.eventTimingMode, stats.sourceMat);
                update_file_progress(progressHandle, kk, numel(files), 1, ...
                    sprintf('Complete: %d event(s) exported', stats.nExport), candLabel);
            catch ME
                nFailed = nFailed + 1;
                append_log('Quick auto EVE failed for %s: %s', file_name_only(candFile), ME.message);
            end
        end
        refresh_mat_list('quiet');
        close_progress_bar(progressHandle);
        if nFailed > 0
            show_operation_result('EVE export completed with errors', ...
                sprintf('%d EVE file(s) saved.\n%d export(s) failed.\n\nSee the Status panel for details.', ...
                nSucceeded, nFailed), 'warning');
        elseif nSucceeded == 1
            show_operation_result('EVE export complete', ...
                sprintf('The EVE file was saved successfully:\n\n%s', exportedFiles{1}), 'success');
        else
            show_operation_result('EVE export complete', ...
                sprintf('%d EVE files were saved successfully.\n\nOutput folder:\n%s', ...
                nSucceeded, state.outDir), 'success');
        end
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

function patterns = parse_file_patterns(patternText, defaultPatterns)
patternText = strtrim(char(string(patternText)));
if isempty(patternText)
    patterns = defaultPatterns;
    return;
end
tokens = regexp(patternText, '[;,]', 'split');
patterns = {};
for ii = 1:numel(tokens)
    pat = strtrim(tokens{ii});
    if isempty(pat), continue; end
    patterns{end+1,1} = pat; %#ok<AGROW>
    if length(pat) >= 4 && strcmpi(pat(end-3:end), '.fif')
        patterns{end+1,1} = [pat '.gz']; %#ok<AGROW>
    end
end
if isempty(patterns)
    patterns = defaultPatterns;
else
    patterns = unique(patterns, 'stable');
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

function [labels,rowFiles,isFile,rowFolderKeys] = make_raw_browser_labels(files,rootDir,viewMode,expandedFolders)
labels = {};
rowFiles = {};
isFile = false(0,1);
rowFolderKeys = {};
if isempty(files), return; end
if nargin < 3 || strcmpi(viewMode,'Flat')
    labels = make_display_names(files,rootDir);
    rowFiles = files(:);
    isFile = true(numel(files),1);
    rowFolderKeys = repmat({''},numel(files),1);
    return;
end
if nargin < 4, expandedFolders = {}; end

[relFolders,fileNames] = raw_file_relative_parts(files,rootDir);
folderNames = raw_unique_cell_stable(relFolders);
for ff = 1:numel(folderNames)
    key = folderNames{ff};
    childIdx = find(strcmp(relFolders,key));
    isOpen = any(strcmp(expandedFolders,key));
    if isOpen
        marker = '-';
    else
        marker = '+';
    end
    labels{end+1,1} = sprintf('[%s] %s (%d)',marker,raw_folder_display_label(key,rootDir),numel(childIdx)); %#ok<AGROW>
    rowFiles{end+1,1} = ''; %#ok<AGROW>
    isFile(end+1,1) = false; %#ok<AGROW>
    rowFolderKeys{end+1,1} = key; %#ok<AGROW>
    if isOpen
        for jj = childIdx(:)'
            labels{end+1,1} = ['    ' fileNames{jj}]; %#ok<AGROW>
            rowFiles{end+1,1} = files{jj}; %#ok<AGROW>
            isFile(end+1,1) = true; %#ok<AGROW>
            rowFolderKeys{end+1,1} = key; %#ok<AGROW>
        end
    end
end
end

function folderKeys = raw_file_folder_keys(files,rootDir)
[folderKeys,~] = raw_file_relative_parts(files,rootDir);
end

function [relFolders,fileNames] = raw_file_relative_parts(files,rootDir)
relFolders = cell(numel(files),1);
fileNames = cell(numel(files),1);
for ii = 1:numel(files)
    rel = files{ii};
    if strncmp(rel,rootDir,numel(rootDir))
        rel = rel(numel(rootDir)+1:end);
        if ~isempty(rel) && (rel(1) == filesep || rel(1) == '/' || rel(1) == '\')
            rel = rel(2:end);
        end
    else
        rel = file_name_only(rel);
    end
    rel = strrep(rel,'\','/');
    slashIdx = find(rel == '/',1,'last');
    if isempty(slashIdx)
        relFolders{ii} = '';
        fileNames{ii} = rel;
    else
        relFolders{ii} = rel(1:slashIdx-1);
        fileNames{ii} = rel(slashIdx+1:end);
    end
end
end

function out = raw_unique_cell_stable(in)
out = {};
for ii = 1:numel(in)
    if ~any(strcmp(out,in{ii}))
        out{end+1,1} = in{ii}; %#ok<AGROW>
    end
end
end

function out = raw_intersect_cell_stable(a,b)
out = {};
for ii = 1:numel(a)
    if any(strcmp(b,a{ii})) && ~any(strcmp(out,a{ii}))
        out{end+1,1} = a{ii}; %#ok<AGROW>
    end
end
end

function label = raw_folder_display_label(key,rootDir)
if nargin < 2
    rootDir = '';
end
if ~isempty(key)
    label = key;
    return;
end

% A file directly inside the selected raw directory previously appeared
% under the ambiguous label "[root]". Include the selected folder and one
% parent level so repeated run names remain identifiable.
rootNorm = strrep(strtrim(rootDir),'\','/');
while numel(rootNorm) > 1 && rootNorm(end) == '/'
    rootNorm(end) = [];
end
[parentDir,rootName] = fileparts(rootNorm);
[~,parentName] = fileparts(parentDir);
if isempty(rootName)
    label = '[selected folder]';
elseif isempty(parentName)
    label = rootName;
else
    label = [parentName '/' rootName];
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
tf = strcmpi(strtrim(runnerName), 'Run_Classic_Spike_Detector_On_One_Raw') || ...
     strcmpi(strtrim(runnerName), 'Step6_Run_Classic_MEG_Spike_Detector_On_One_Raw') || ...
     strcmpi(strtrim(runnerName), 'Step6_Run_Classic_Spike_Detector_On_One_Raw') || ...
     contains(lower(strtrim(runnerName)), 'classic');
end
function tf = is_model_runner(runnerName)
runnerName = strtrim(runnerName);
tf = strcmpi(runnerName, 'Run_Model_On_One_Raw') || ...
     strcmpi(runnerName, 'Run_Feature_Classifier_On_One_Raw');
end
function step6Mat = run_step6_runner(runnerName,rawFile,modelFile,outDir,optsRun)
step6Mat = '';
if strcmpi(strtrim(runnerName), 'Run_Classic_Spike_Detector_On_One_Raw') && exist(runnerName,'file') ~= 2 && exist('Step6_Run_Classic_Spike_Detector_On_One_Raw','file') == 2
    runnerName = 'Step6_Run_Classic_Spike_Detector_On_One_Raw';
end
if ~isdeployed && exist(runnerName,'file') ~= 2
    error(['Detector runner function was not found on the MATLAB path:\n%s\n\n' ...
        'Add the folder containing your detector runner function.'],runnerName);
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

fprintf('\nRunning detector function %s...\n',runnerName);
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
    if isdeployed
        if strcmpi(runnerName,'Run_Model_On_One_Raw')
            out = Run_Model_On_One_Raw(rawFile,modelFile,outDir,optsRun);
        elseif strcmpi(runnerName,'Run_Feature_Classifier_On_One_Raw')
            out = Run_Feature_Classifier_On_One_Raw(rawFile,modelFile,outDir,optsRun);
        elseif strcmpi(runnerName,'Run_Classic_Spike_Detector_On_One_Raw')
            out = Run_Classic_Spike_Detector_On_One_Raw(rawFile,modelFile,outDir,optsRun);
        else
            out = feval(runnerName,rawFile,modelFile,outDir,optsRun);
        end
    else
        out = feval(runnerName,rawFile,modelFile,outDir,optsRun);
    end
catch ME1
    if is_model_runner(runnerName) || is_classic_runner(runnerName)
        fprintf(2,'\n%s failed after %.1f sec. Keeping the original error.\n',runnerName,toc(tStep6));
        rethrow(ME1);
    end
    try
        out = feval(runnerName,rawFile,modelFile,outDir);
    catch ME2
        try
            out = feval(runnerName,optsRun);
        catch ME3
            fprintf(2,'\nAll detector call signatures failed.\n');
            fprintf(2,'Attempt 1: %s(rawFile, modelFile, outDir, optsRun)\n%s\n',runnerName,ME1.message);
            fprintf(2,'Attempt 2: %s(rawFile, modelFile, outDir)\n%s\n',runnerName,ME2.message);
            fprintf(2,'Attempt 3: %s(optsRun)\n%s\n',runnerName,ME3.message);
            rethrow(ME3);
        end
    end
end
fprintf('Detector returned after %.1f sec.\n',toc(tStep6));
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
rawBase = regexprep(rawBase,'\.gz$','');
rawBase = regexprep(rawBase,'_DS$','');
rawBase = regexprep(rawBase,'_raw$','');
patterns = {[rawBase '*model_candidates*refined_full.mat'], ...
    [rawBase '*feature_classifier_candidates*refined_full.mat'], ...
    [rawBase '*classic*candidates*refined_full.mat'], ...
    [rawBase '*model_candidates*.mat'], ...
    [rawBase '*feature_classifier_candidates*.mat'], ...
    [rawBase '*classic*candidates*.mat']};
bestTime = -inf;
for pp = 1:numel(patterns)
    L = dir(fullfile(outDir,patterns{pp}));
    for ii = 1:numel(L)
        cand = fullfile(L(ii).folder,L(ii).name);
        if L(ii).datenum > bestTime && candidate_matches_raw_file(cand, rawFile)
            bestTime = L(ii).datenum;
            step6Mat = cand;
        end
    end
end
end

function tf = candidate_matches_raw_file(candidateMat, rawFile)
tf = false;
try
    S = load(candidateMat, 'opts', 'Tfull', 'rawFile');
catch
    return;
end
rawCanon = canonical_path_for_match(rawFile);
rawBase = canonical_file_base_for_match(rawFile);
candRaw = '';
if isfield(S, 'opts') && isfield(S.opts, 'rawFile') && ~isempty(S.opts.rawFile)
    candRaw = S.opts.rawFile;
elseif isfield(S, 'rawFile') && ~isempty(S.rawFile)
    candRaw = S.rawFile;
elseif isfield(S, 'Tfull') && istable(S.Tfull) && ismember('rawFile', S.Tfull.Properties.VariableNames) && height(S.Tfull) > 0
    candRaw = S.Tfull.rawFile{1};
end
if isempty(candRaw)
    tf = true;
    return;
end
candCanon = canonical_path_for_match(candRaw);
candBase = canonical_file_base_for_match(candRaw);
tf = strcmpi(candCanon, rawCanon) || strcmpi(candBase, rawBase);
end

function p = canonical_path_for_match(p)
p = char(string(p));
p = strrep(p, '\', '/');
p = regexprep(p, '/+', '/');
p = lower(strtrim(p));
end

function b = canonical_file_base_for_match(p)
[~, b] = fileparts(char(string(p)));
b = regexprep(b, '\.fif$', '', 'ignorecase');
b = regexprep(b, '\.gz$', '', 'ignorecase');
b = regexprep(b, '_DS$', '', 'ignorecase');
b = regexprep(b, '_raw$', '', 'ignorecase');
b = lower(strtrim(b));
end

function nCandidates = validate_step6_mat(step6Mat)
S = load(step6Mat,'Tfull','opts');
if ~isfield(S,'Tfull')
    error('Selected candidate file does not contain Tfull:\n%s',step6Mat);
end
if ~isfield(S,'opts')
    warning('Selected candidate file does not contain opts. Review may still open, but raw file recovery may fail.');
elseif ~isfield(S.opts,'rawFile') || isempty(S.opts.rawFile)
    warning('Candidate-file opts.rawFile is missing. Review may not know which FIF to load.');
end
nCandidates = height(S.Tfull);
fprintf('Validated candidate file: %d candidates.\n',nCandidates);
end

function open_step7a_review(step6Mat, reviewOpts)
if nargin < 2 || isempty(reviewOpts), reviewOpts = struct(); end
[step6OutDir,fileName,ext] = fileparts(step6Mat);
filePattern = [fileName ext];
if isdeployed
    fprintf('\nOpening SpikeScout Review with Interactive_Review_Completed_Model_Events for:\n%s\n',step6Mat);
    Interactive_Review_Completed_Model_Events(filePattern,step6OutDir,reviewOpts);
    return;
end
reviewerCandidates = { ...
    'Interactive_Review_Completed_Model_Events', ...
    'Step7a30_Interactive_Review_Completed_Model_Events', ...
    'Step7a26_Interactive_Review_Completed_Model_Events', ...
    'Step7a20_Interactive_Review_Completed_Model_Events', ...
    'Step7a17_Interactive_Review_Completed_Model_Events'};
skipped = {};
for ii = 1:numel(reviewerCandidates)
    cand = reviewerCandidates{ii};
    if ~isdeployed && exist(cand,'file') ~= 2
        continue;
    end
    if ~isdeployed
        try
            nIn = nargin(cand);
        catch
            nIn = -1;
        end
        if ~(nIn < 0 || nIn >= 2)
            skipped{end+1,1} = sprintf('%s accepts %d input(s)', cand, nIn); %#ok<AGROW>
            continue;
        end
    end
    fprintf('\nOpening SpikeScout Review with %s for:\n%s\n',cand,step6Mat);
    try
        if nIn < 0 || nIn >= 3
            feval(cand,filePattern,step6OutDir,reviewOpts);
        else
            feval(cand,filePattern,step6OutDir);
        end
        return;
    catch ME
        msgText = ME.message;
        isMissing = strcmp(ME.identifier,'MATLAB:UndefinedFunction') || ...
            contains(msgText,['Undefined function ''' cand '''']) || ...
            contains(msgText,['Undefined function or variable ''' cand '''']);
        if isMissing
            skipped{end+1,1} = sprintf('%s not available in this app/session', cand); %#ok<AGROW>
            continue;
        end
        rethrow(ME);
    end
end
msg = sprintf('No compatible SpikeScout review function was found.');
if ~isempty(skipped)
    msg = sprintf('%s\nTried:\n  %s', msg, strjoin(skipped, '\n  '));
end
error('%s\n\nFor compiled SpikeScout, include Interactive_Review_Completed_Model_Events.m with -a when running mcc.', msg);
end

function [opts, ok] = quick_auto_eve_options_dialog(opts)
ok = false;
w = 540; h = 590;
d = dialog('Name','Quick auto-spike EVE export', ...
    'WindowStyle','modal','Units','pixels','Position',[100 100 w h]);
movegui(d,'center');
bg = get(d,'Color');
uicontrol(d,'Style','text','Units','pixels','Position',[20 553 500 23], ...
    'String','Auto-spike filters and timing (same rules as the reviewer)', ...
    'HorizontalAlignment','left','FontWeight','bold','BackgroundColor',bg);
settingsText = 'No saved review settings; using reviewer defaults.';
if ~isempty(opts.settingsSource)
    settingsText = ['Saved settings: ' file_name_only(opts.settingsSource)];
end
uicontrol(d,'Style','text','Units','pixels','Position',[20 525 500 22], ...
    'String',settingsText,'TooltipString',opts.settingsSource, ...
    'HorizontalAlignment','left','BackgroundColor',bg);

% Every score criterion is independently optional; finite values enable it.
fields = {'minSpikeScore','maxArtifactScore','minProb','minTemplateScore', ...
    'minFocalityScore','minClassicScore','minTransientScore','minAidScore','maxExtentFrac'};
labels = {'Spike score >=','Artifact <=','Model prob >=','Template >=', ...
    'Focality >=','Classic shape >=','Transient z score >=','Review aid >=','Extent <= (%)'};
fallback = [0.70 0.30 0.85 0.60 0.40 0.60 0.60 0.70 0.35];
edits = cell(size(fields)); checks = cell(size(fields));
for jj = 1:numel(fields)
    y = 490 - 31*(jj-1);
    v = opts.(fields{jj});
    checks{jj} = uicontrol(d,'Style','checkbox','Units','pixels','Position',[25 y 230 22], ...
        'String',labels{jj},'Value',isfinite(v),'BackgroundColor',bg,'Callback',@apply_enable);
    if ~isfinite(v), v = fallback(jj); end
    if strcmp(fields{jj},'maxExtentFrac'), v = 100*v; end
    edits{jj} = uicontrol(d,'Style','edit','Units','pixels','Position',[270 y 80 24], ...
        'String',sprintf('%.3g',v),'BackgroundColor','w');
end

uicontrol(d,'Style','text','Units','pixels','Position',[25 204 210 22], ...
    'String','Event timing','HorizontalAlignment','left','BackgroundColor',bg);
timingModes = {'candidate','gfp_peak','spike_onset'};
timingIndex = find(strcmp(timingModes,opts.eventTimingMode),1);
if isempty(timingIndex), timingIndex = 2; end
timingPopup = uicontrol(d,'Style','popupmenu','Units','pixels','Position',[270 204 235 24], ...
    'String',{'Candidate time','GFP peak','Spike onset'},'Value',timingIndex,'Callback',@apply_enable);
uicontrol(d,'Style','text','Units','pixels','Position',[25 177 480 20], ...
    'String','Merging uses GFP/onset timing, just as in the reviewer.', ...
    'HorizontalAlignment','left','BackgroundColor',bg);
uicontrol(d,'Style','text','Units','pixels','Position',[25 150 210 22], ...
    'String','GFP region','HorizontalAlignment','left','BackgroundColor',bg);
regions = {'Global','Left','Right','Anterior','Posterior'};
regionIndex = find(strcmpi(regions,opts.gfpDisplayType),1);
if isempty(regionIndex), regionIndex = 1; end
regionPopup = uicontrol(d,'Style','popupmenu','Units','pixels','Position',[270 150 235 24], ...
    'String',regions,'Value',regionIndex);
mergeChk = uicontrol(d,'Style','checkbox','Units','pixels','Position',[25 119 220 22], ...
    'String','Merge duplicates','Value',logical(opts.mergeDuplicates), ...
    'BackgroundColor',bg,'Callback',@apply_enable);
mergeEdit = uicontrol(d,'Style','edit','Units','pixels','Position',[270 119 80 24], ...
    'String',sprintf('%.3g',opts.mergeWindowMs),'BackgroundColor','w');
uicontrol(d,'Style','text','Units','pixels','Position',[360 121 100 20], ...
    'String','ms','HorizontalAlignment','left','BackgroundColor',bg);
uicontrol(d,'Style','text','Units','pixels','Position',[25 88 220 22], ...
    'String','EVE event code','HorizontalAlignment','left','BackgroundColor',bg);
codeEdit = uicontrol(d,'Style','edit','Units','pixels','Position',[270 88 80 24], ...
    'String',sprintf('%d',opts.spikeCode),'BackgroundColor','w');
refreshChk = uicontrol(d,'Style','checkbox','Units','pixels','Position',[25 57 480 22], ...
    'String','Recompute scores (leave off to match saved manual review)', ...
    'Value',logical(opts.overwriteExistingAutoFeedback),'BackgroundColor',bg);
uicontrol(d,'Style','pushbutton','Units','pixels','Position',[25 15 95 30], ...
    'String','Defaults','Callback',@use_defaults);
uicontrol(d,'Style','pushbutton','Units','pixels','Position',[310 15 90 30], ...
    'String','Cancel','Callback',@cancel_dialog);
uicontrol(d,'Style','pushbutton','Units','pixels','Position',[415 15 95 30], ...
    'String','Export','FontWeight','bold','Callback',@accept_dialog);
apply_enable();
uiwait(d);

    function apply_enable(~,~)
        for ii = 1:numel(fields)
            set(edits{ii},'Enable',quick_onoff(get(checks{ii},'Value') ~= 0));
        end
        set(mergeEdit,'Enable',quick_onoff(get(mergeChk,'Value') ~= 0));
        if get(mergeChk,'Value') ~= 0 && get(timingPopup,'Value') == 1
            set(timingPopup,'Value',2);
        end
    end
    function use_defaults(~,~)
        dflt = quick_auto_eve_default_options();
        for ii = 1:numel(fields)
            v = dflt.(fields{ii});
            set(checks{ii},'Value',isfinite(v));
            if ~isfinite(v), v = fallback(ii); end
            if strcmp(fields{ii},'maxExtentFrac'), v = 100*v; end
            set(edits{ii},'String',sprintf('%.3g',v));
        end
        set(timingPopup,'Value',2);
        set(regionPopup,'Value',1);
        set(mergeChk,'Value',logical(dflt.mergeDuplicates));
        set(mergeEdit,'String',sprintf('%.3g',dflt.mergeWindowMs));
        set(codeEdit,'String',sprintf('%d',dflt.spikeCode));
        set(refreshChk,'Value',logical(dflt.overwriteExistingAutoFeedback));
        apply_enable();
    end
    function cancel_dialog(~,~)
        ok = false;
        if ishandle(d), delete(d); end
    end
    function accept_dialog(~,~)
        try
            for ii = 1:numel(fields)
                if get(checks{ii},'Value') ~= 0
                    hi = 1;
                    if strcmp(fields{ii},'maxExtentFrac'), hi = 100; end
                    v = parse_edit(edits{ii},labels{ii},0,hi);
                    if hi == 100, v = v/100; end
                    opts.(fields{ii}) = v;
                else
                    opts.(fields{ii}) = NaN;
                end
            end
            opts.eventTimingMode = timingModes{get(timingPopup,'Value')};
            opts.gfpDisplayType = regions{get(regionPopup,'Value')};
            opts.mergeDuplicates = get(mergeChk,'Value') ~= 0;
            if opts.mergeDuplicates
                opts.mergeWindowMs = parse_edit(mergeEdit,'Merge window',0,5000);
            end
            opts.spikeCode = round(parse_edit(codeEdit,'EVE event code',1,999999));
            opts.overwriteExistingAutoFeedback = get(refreshChk,'Value') ~= 0;
            ok = true;
            if ishandle(d), delete(d); end
        catch ME
            errordlg(ME.message,'Invalid quick export setting','modal');
        end
    end
    function v = parse_edit(hEdit,labelText,lo,hi)
        v = str2double(strtrim(get(hEdit,'String')));
        if ~isfinite(v) || v < lo || v > hi
            error('%s must be between %.3g and %.3g.',labelText,lo,hi);
        end
    end
end

function s = quick_onoff(tf)
if tf, s = 'on'; else, s = 'off'; end
end

function s = quick_auto_eve_filter_summary(opts)
fields = {'minSpikeScore','maxArtifactScore','minProb','minTemplateScore', ...
    'minFocalityScore','minClassicScore','minTransientScore','minAidScore','maxExtentFrac'};
labels = {'spike >=','artifact <=','prob >=','template >=','focality >=', ...
    'classic >=','transient >=','aid >=','extent <='};
parts = {};
for ii = 1:numel(fields)
    v = opts.(fields{ii});
    if ~isfinite(v), continue; end
    if strcmp(fields{ii},'maxExtentFrac')
        parts{end+1} = sprintf('%s %.3g%%',labels{ii},100*v); %#ok<AGROW>
    else
        parts{end+1} = sprintf('%s %.3g',labels{ii},v); %#ok<AGROW>
    end
end
if isempty(parts)
    parts{end+1} = 'no score filters (all unreviewed candidates eligible)';
end
parts{end+1} = ['timing ' opts.eventTimingMode ' (' opts.gfpDisplayType ')'];
if opts.mergeDuplicates
    parts{end+1} = sprintf('merge %.3g ms',opts.mergeWindowMs);
else
    parts{end+1} = 'no merge';
end
parts{end+1} = sprintf('code %d',opts.spikeCode);
s = strjoin(parts,', ');
end

function label = quick_auto_eve_filename_label(opts)
parts = {'quick_auto_spike',sprintf('%d',opts.spikeCode),opts.eventTimingMode,lower(opts.gfpDisplayType)};
fields = {'minSpikeScore','maxArtifactScore','minProb','minTemplateScore', ...
    'minFocalityScore','minClassicScore','minTransientScore','minAidScore','maxExtentFrac'};
labels = {'spk','art','prob','tpl','foc','cls','tr','aid','ext'};
for ii = 1:numel(fields)
    if isfinite(opts.(fields{ii}))
        parts{end+1} = sprintf('%s%g',labels{ii},100*opts.(fields{ii})); %#ok<AGROW>
    end
end
if opts.mergeDuplicates
    parts{end+1} = sprintf('merge%gms',opts.mergeWindowMs);
else
    parts{end+1} = 'nomerge';
end
label = strjoin(parts,'_');
end

function opts = quick_auto_eve_default_options()
opts = struct();
% All criteria are optional. Keep score/artifact enabled for legacy defaults.
opts.minSpikeScore = 0.70;
opts.maxArtifactScore = 0.30;
opts.minProb = NaN;
opts.minTemplateScore = NaN;
opts.minFocalityScore = NaN;
opts.minClassicScore = NaN;
opts.minTransientScore = NaN;
opts.minAidScore = NaN;
opts.maxExtentFrac = NaN;
opts.eventTimingMode = 'gfp_peak';
opts.gfpDisplayType = 'Global';
opts.mergeDuplicates = true;
opts.mergeWindowMs = 100; % Same window as the reviewer (formerly quick used 50).
opts.spikeCode = 1111;
opts.overwriteExistingAutoFeedback = false; % Preserve saved manual-review scores.
opts.useSpikeWaveTemplate = true;
opts.spikeTemplateFile = '';
opts.settingsSource = '';
opts.reviewerTimingOptions = struct();
if isdeployed
    opts.ftRoot = '';
    opts.mneRoot = '';
else
    opts.ftRoot = first_existing_dir({ ...
        '/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022', ...
        '/data/MEG/meg_tools/fieldtrip/fieldtrip_2022', ...
        '/usr/local/MATLAB_Tools/fieldtrip_2022'});
    opts.mneRoot = first_existing_dir({ ...
        '/MEG_data/MEG_Tools/mne', ...
        '/data/MEG/meg_tools/mne', ...
        fullfile(opts.ftRoot,'external','mne')});
end
end

function sourceMat = quick_auto_eve_source_file(candidateMat)
[folder,base,~] = fileparts(candidateMat);
if endsWith(base,'_interactive_reviewed')
    sourceMat = candidateMat;
    return;
end
base = regexprep(base,'_autofeedback$','');
reviewMat = fullfile(folder,[base '_interactive_reviewed.mat']);
if exist(reviewMat,'file') == 2 && quick_auto_eve_same_candidates(candidateMat,reviewMat)
    sourceMat = reviewMat; % Same saved table/labels/timing as manual export.
else
    % Do not silently substitute stale/legacy batch scores for a fresh raw
    % candidate file. Explicitly selected autofeedback MATs still work.
    sourceMat = candidateMat;
end
end

function same = quick_auto_eve_same_candidates(candidateMat,reviewMat)
same = false;
try
    tables = cell(2,1);
    files = {candidateMat,reviewMat};
    for ii = 1:2
        info = whos('-file',files{ii});
        for nm = {'Treviewed','Tfull','Tfeedback','TfullFeedback'}
            if any(strcmp({info.name},nm{1}))
                S = load(files{ii},nm{1});
                tables{ii} = S.(nm{1});
                break;
            end
        end
        if ~istable(tables{ii}), return; end
    end
    A = tables{1}; B = tables{2};
    if height(A) ~= height(B), return; end
    if ismember('rawFile',A.Properties.VariableNames) && ismember('rawFile',B.Properties.VariableNames)
        if ~isequal(string(A.rawFile),string(B.rawFile)), return; end
    end
    for nm = {'refinedSampleLocal','modelCenterSampleLocal','eventSample','sample','eventTimeSec','time_sec'}
        if ismember(nm{1},A.Properties.VariableNames) && ismember(nm{1},B.Properties.VariableNames)
            same = isequaln(A.(nm{1}),B.(nm{1}));
            return;
        end
    end
catch
    % If identity cannot be established, recompute from the selected file.
end
end

function opts = quick_auto_eve_load_review_settings(candidateMat, opts)
sourceMat = quick_auto_eve_source_file(candidateMat);
try
    available = whos('-file',sourceMat);
    wanted = intersect({'opts','Treviewed','Tfeedback','TfullFeedback','Tfull'}, {available.name});
    S = load(sourceMat,wanted{:});
    saved = struct();
    if isfield(S,'opts') && isstruct(S.opts), saved = S.opts; end
    T = table();
    for tableName = {'Treviewed','Tfeedback','TfullFeedback','Tfull'}
        if isfield(S,tableName{1}) && istable(S.(tableName{1}))
            T = S.(tableName{1}); break;
        end
    end
    mapping = { ...
        'minSpikeScore','autoSpikeScoreMin','autoSpikeUseScore'; ...
        'maxArtifactScore','autoSpikeArtifactMax','autoSpikeUseArtifact'; ...
        'minProb','autoSpikeProbMin','autoSpikeUseProb'; ...
        'minTemplateScore','autoSpikeTemplateMin','autoSpikeUseTemplate'; ...
        'minFocalityScore','autoSpikeFocalityMin','autoSpikeUseFocality'; ...
        'minClassicScore','autoSpikeClassicMin','autoSpikeUseClassic'; ...
        'minTransientScore','autoSpikeTransientMin','autoSpikeUseTransient'; ...
        'minAidScore','autoSpikeAidMin','autoSpikeUseAid'; ...
        'maxExtentFrac','autoSpikeExtentMax','autoSpikeUseExtent'};
    foundSettings = false;
    for ii = 1:size(mapping,1)
        [value,found] = quick_saved_scalar(saved,T,mapping{ii,2});
        useValue = true;
        if ~isempty(mapping{ii,3})
            [useValue,foundUse] = quick_saved_scalar(saved,T,mapping{ii,3});
            if ~foundUse
                if ii <= 2, useValue = true; else, continue; end
            end
        end
        if ~logical(useValue)
            opts.(mapping{ii,1}) = NaN;
            foundSettings = true;
            continue;
        end
        if ~found || ~isfinite(value), continue; end
        opts.(mapping{ii,1}) = value;
        foundSettings = true;
    end
    timingFields = {'reviewWinSec','peakSearchSec','matchStep6Bandpass', ...
        'onsetBaselineSec','onsetSearchSec','onsetThresholdMad','onsetSustainMad', ...
        'onsetSustainMs','onsetSmoothMs','onsetMinPeakFraction','onsetMinSnr'};
    for ii = 1:numel(timingFields)
        nm = timingFields{ii};
        if isfield(saved,nm), opts.reviewerTimingOptions.(nm) = saved.(nm); end
    end
    if isfield(saved,'eventTimingModeDefault') && ~isempty(saved.eventTimingModeDefault)
        mode = lower(char(string(saved.eventTimingModeDefault)));
        if contains(mode,'onset'), opts.eventTimingMode = 'spike_onset';
        elseif contains(mode,'gfp'), opts.eventTimingMode = 'gfp_peak';
        else, opts.eventTimingMode = 'candidate'; end
        foundSettings = true;
    elseif isfield(saved,'snapToGfpPeakDefault')
        if saved.snapToGfpPeakDefault, opts.eventTimingMode = 'gfp_peak';
        else, opts.eventTimingMode = 'candidate'; end
    end
    if isfield(saved,'gfpDisplayType') && ~isempty(saved.gfpDisplayType)
        opts.gfpDisplayType = char(string(saved.gfpDisplayType));
    end
    if isfield(saved,'mergeDuplicateTimepointsDefault')
        opts.mergeDuplicates = logical(saved.mergeDuplicateTimepointsDefault);
    end
    if isfield(saved,'snapDedupWindowMs')
        opts.mergeWindowMs = double(saved.snapDedupWindowMs);
    end
    % Older review saves did not persist the checkbox, but did record the window.
    if ~isfield(saved,'autoEveParityVersion') && ismember('gfpDuplicateWindowMs',T.Properties.VariableNames)
        windowMs = double(T.gfpDuplicateWindowMs);
        windowMs = windowMs(isfinite(windowMs) & windowMs > 0);
        if ~isempty(windowMs)
            opts.mergeDuplicates = true;
            opts.mergeWindowMs = windowMs(1);
        end
    end
    if isempty(opts.spikeTemplateFile) && isfield(saved,'spikeTemplateFile')
        opts.spikeTemplateFile = char(string(saved.spikeTemplateFile));
        opts.useSpikeWaveTemplate = ~isempty(opts.spikeTemplateFile);
    end
    if foundSettings, opts.settingsSource = sourceMat; end
catch ME
    warning('SpikeScout:QuickExportSettings', ...
        'Could not load saved reviewer settings; using defaults: %s',ME.message);
end
end

function [v,found] = quick_saved_scalar(saved,T,name)
v = NaN; found = false;
if isfield(saved,name) && isscalar(saved.(name)) && ...
        (isnumeric(saved.(name)) || islogical(saved.(name)))
    v = double(saved.(name)); found = true;
elseif height(T) > 0 && ismember(name,T.Properties.VariableNames)
    values = T.(name);
    if isnumeric(values) || islogical(values)
        values = double(values(:));
        if all(values == values(1))
            v = values(1); found = true;
        end
    end
end
end

function [eveFile, stats] = quick_export_auto_spike_eve_from_candidate(candidateMat, opts)
if nargin < 2 || isempty(opts), opts = quick_auto_eve_default_options(); end
if exist(candidateMat,'file') ~= 2
    error('Candidate MAT not found:\n%s',candidateMat);
end
[step6Dir,step6Base,~] = fileparts(candidateMat);
baseForOutput = regexprep(step6Base,'_(autofeedback|interactive_reviewed)$','');
sourceMat = quick_auto_eve_source_file(candidateMat);
[sourceDir,sourceBase,sourceExt] = fileparts(sourceMat);
reviewOpts = opts.reviewerTimingOptions;
reviewOpts.headlessAutoExport = true;
% EVE export must not persist review or automatic-feedback sidecar files.
reviewOpts.resumeExistingReview = false;
reviewOpts.computeReviewSupportScores = true;
reviewOpts.autoExportRefreshScores = logical(opts.overwriteExistingAutoFeedback);
reviewOpts.autoExportBaseMat = fullfile(step6Dir,[baseForOutput '.mat']);
reviewOpts.autoExportListLabel = quick_auto_eve_filename_label(opts);
reviewOpts.eventTimingModeDefault = opts.eventTimingMode;
reviewOpts.snapToGfpPeakDefault = ~strcmp(opts.eventTimingMode,'candidate');
reviewOpts.gfpDisplayType = opts.gfpDisplayType;
reviewOpts.mergeDuplicateTimepointsDefault = logical(opts.mergeDuplicates);
reviewOpts.snapDedupWindowMs = opts.mergeWindowMs;
reviewOpts.reviewedSpikeCode = opts.spikeCode;
mapping = { ...
    'minSpikeScore','autoSpikeScoreMin','autoSpikeUseScore'; ...
    'maxArtifactScore','autoSpikeArtifactMax','autoSpikeUseArtifact'; ...
    'minProb','autoSpikeProbMin','autoSpikeUseProb'; ...
    'minTemplateScore','autoSpikeTemplateMin','autoSpikeUseTemplate'; ...
    'minFocalityScore','autoSpikeFocalityMin','autoSpikeUseFocality'; ...
    'minClassicScore','autoSpikeClassicMin','autoSpikeUseClassic'; ...
    'minTransientScore','autoSpikeTransientMin','autoSpikeUseTransient'; ...
    'minAidScore','autoSpikeAidMin','autoSpikeUseAid'; ...
    'maxExtentFrac','autoSpikeExtentMax','autoSpikeUseExtent'};
for ii = 1:size(mapping,1)
    v = opts.(mapping{ii,1});
    reviewOpts.(mapping{ii,3}) = isfinite(v);
    if isfinite(v), reviewOpts.(mapping{ii,2}) = v; end
end
reviewOpts.spikeTemplateFile = opts.spikeTemplateFile;
reviewOpts.useSpikeWaveTemplate = opts.useSpikeWaveTemplate && ~isempty(opts.spikeTemplateFile);
if ~isempty(opts.ftRoot), reviewOpts.ftRoot = opts.ftRoot; end
if ~isempty(opts.mneRoot), reviewOpts.mneRoot = opts.mneRoot; end
if isfield(opts,'progressCallback'), reviewOpts.progressCallback = opts.progressCallback; end
% One code path, not a second approximation of review timing and merging.
results = Interactive_Review_Completed_Model_Events([sourceBase sourceExt],sourceDir,reviewOpts);
if isempty(results) || isempty(results{1})
    error('SpikeScout:NoAutoSpikes','No candidates were available for auto-spike export.');
end
stats = results{1};
eveFile = stats.eveFile;
end

function d = first_existing_dir(candidates)
d = '';
for ii = 1:numel(candidates)
    c = candidates{ii};
    if ~isempty(c) && exist(c, 'dir') == 7
        d = c;
        return;
    end
end
end

function configFile = spikescout_launcher_config_file()
try
    configDir = fullfile(prefdir, 'SpikeScout');
catch
    configDir = fullfile(tempdir, 'SpikeScout');
end
configFile = fullfile(configDir, 'launcher_config.mat');
end

function cfg = load_spikescout_launcher_config(configFile)
cfg = struct();
try
    if exist(configFile, 'file') == 2
        S = load(configFile, 'cfg');
        if isfield(S, 'cfg') && isstruct(S.cfg)
            cfg = S.cfg;
        end
    end
catch
    cfg = struct();
end
end

function state = apply_spikescout_launcher_config_to_state(state)
cfg = state.config;
if ~isstruct(cfg) || isempty(fieldnames(cfg))
    return;
end
charFields = {'rawDir','outDir','modelFile','spikeTemplateFile','rawFilter'};
for ii = 1:numel(charFields)
    nm = charFields{ii};
    if isfield(cfg, nm) && ~isempty(cfg.(nm))
        state.(nm) = char(string(cfg.(nm)));
    end
end
if isfield(cfg, 'figurePosition') && isnumeric(cfg.figurePosition) && numel(cfg.figurePosition) == 4
    state.figPosition = double(cfg.figurePosition(:))';
end
end
