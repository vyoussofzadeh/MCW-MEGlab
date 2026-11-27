function exportResults = Interactive_Review_Completed_Model_Events(filePattern, step6OutDir, optsIn)
%% ------------------------------------------------------------------------
% Step7a_Interactive_Review_Completed_Model_Events.m
%
% Interactive review/feedback of completed model-detected events.
%
% Input:
%   Step 6 full MAT files:
%     *_model_candidates_gt75_refined_full.mat
%
% For each event, displays:
%   1) Butterfly plot around event
%   2) GFP/global energy trace
%   3) Sensor-layout waveform map
%   4) Spatial sensor amplitude map at local GFP peak
%
% Keyboard:
%   1 = true spike
%   0 = false positive / no-spike
%   u = unsure
%   n/right/space = next without changing label
%   b/left = back
%   s = save
%   q/escape = save and quit
%
% Output per Step 6 file:
%   *_interactive_reviewed.mat
%   *_interactive_reviewed.csv
%   *_interactive_reviewed.xlsx
%
% Output table has:
%   reviewLabel:
%       1   true spike
%       0   false positive / no-spike
%       NaN unsure / not reviewed
%
%   reviewType:
%       true_spike
%       false_positive
%       unsure
% -------------------------------------------------------------------------

% headlessAutoExport uses the SAME filters, timing, merge and EVE writer as
% the navigator. Normal calls still open the interactive reviewer.
exportResults = {};
clc;
if nargin < 3 || isempty(optsIn)
    optsIn = struct();
end

%% ======================== USER SETTINGS =================================

opts.ftRoot  = '/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022';
opts.mneRoot = '/MEG_data/MEG_Tools/mne';

% % Folder containing Step 6 completed full MAT files
% opts.step6OutDir = '/home/vyoussofzadeh/github/MCW-MEGlab/MCW-MEGlab/Projects/Deeplearning_spike/Data/model_outputs_gt75_bp5_50_m250_p500';
% % Pattern from Step 6 batch output
% opts.filePattern = '*_model_candidates_gt75_refined_full.mat';

opts.step6OutDir = step6OutDir; %'/data/MEG/Research/SpikeDetection/DL_modeloutput';
opts.filePattern = filePattern;% 'baer_jessica_Run02_spont_eyesclosed_raw_t_sss_ecgClean_raw_DS_model_candidates_gt70_refined_full.mat';

% opts.navigatorTableFontSize = 5;   % try 6 if still too large

% Event analysis and visible waveform windows, in seconds.
opts.reviewWinSec = [-0.750 0.750];
opts.traceWinSec = [-5 5];

% Local peak search window shown in display
opts.peakSearchSec = [-0.150 0.150];

% Overlay currently listed/table-filtered candidates on the time-course panel
opts.showListedEventMarkers = true;
opts.listedEventMarkerColor = [0.90 0.20 0.65];
opts.listedEventMarkerLineStyle = '--';
opts.listedEventMarkerLineWidth = 1.8;
opts.showAutoSpikeEventMarkers = false;
opts.autoSpikeEventMarkerColor = [0.10 0.60 0.20];
opts.autoSpikeEventMarkerLineStyle = '--';
opts.autoSpikeEventMarkerLineWidth = 1.0;

% Display options
opts.nButterflyChannels = 40;     % top active channels in butterfly
opts.maxSensorWaveforms = 306;    % lower to 120 if display is slow

opts.sensorMapSensorType = 'mag';

% Apply same filter during display if Step 6 opts says so
opts.matchStep6Bandpass = true;

% Continue where you left off if reviewed file exists
opts.resumeExistingReview = true;

% Export reviewed EVE file after save
opts.exportReviewedEve = true;
opts.reviewedSpikeCode = 1111;
opts.reviewedNoSpikeCode = 2222;
opts.listedEventCode = 9999;      % used for unreviewed rows exported from navigator

% Review navigation
opts.startAtFirstCandidate = true;
opts.computeReviewSupportScores = true;
opts.spatialClusterActivePrctile = 90;
opts.spatialClusterNeighborRadius = 0.25;
opts.topoClusterActivePrctile = 85;
opts.topoClusterMinFracPeak = 0.40;
opts.topoClusterMinActiveSensors = 4;
opts.topoClusterMaxExtentFrac = 0.45;
opts.topoClusterMinDominance = 0.18;
opts.gfpDisplayOptions = {'Global','Left','Right','Anterior','Posterior'};
opts.gfpDisplayType = 'Global';
opts.showReviewNavigator = true;
% opts.navigatorTablePosition = [0.03 0.03 0.94 0.91];
opts.navigatorTablePosition = [0.02 0.03 0.55 0.92];
% opts.navigatorColumnWidth = {35, 65, 65, 80, 95};
opts.navigatorColumnWidth = {55, 95, 95, 110, 170};

% Thin probability strip
opts.axProbPos = [0.61 0.875 0.34 0.045];

% Move GFP lower and make it a bit smaller
opts.axGfpPos  = [0.61 0.620 0.34 0.120];

% Move sensor map lower if needed, but keep it large
opts.axMapPos  = [0.55 0.035 0.42 0.530];

% Candidate table uses the full right panel
opts.navigatorTablePosition = [0.03 0.03 0.94 0.91];

opts.showProbabilityNavigator = false;
opts.probNavigatorShowThreshold = true;
opts.probNavigatorBarWidth = 1.0;

% Probability bar plot display
opts.probNavigatorBarWidth = 0.45;   % smaller = more space between bars
opts.probNavigatorXLabelEvery = 1;   % show every candidate number
opts.probNavigatorEdgeColor = [0.15 0.15 0.15];
opts.probNavigatorLineWidth = 0.25;

%% ---- Probability navigator ---------------------------------------------

opts.showProbabilityNavigator = false;

% Right-side navigator layout
opts.probNavigatorAxesPosition = [0.06 0.67 0.88 0.27];  % top bar plot
opts.navigatorTablePosition    = [0.03 0.03 0.94 0.58];  % bottom table

% Probability display
opts.probNavigatorShowThreshold = true;
opts.probNavigatorBarWidth = 1.0;


%% ---- GUI layout ---------------------------------------------------------

% Keep controls, the three linked review plots, and the candidate table in
% coordinated windows without squeezing the traces or table columns.
opts.useSeparateNavigatorFigure = true;
opts.useSeparateReviewPlotFigure = true;

opts.mainFigPosition       = [0.01 0.05 0.64 0.16];
opts.reviewPlotFigPosition = [0.01 0.26 0.64 0.70];
opts.navigatorFigPosition  = [0.66 0.06 0.33 0.92];
opts.probabilityFigPosition = [0.10 0.02 0.80 0.23];
opts.autoOpenProbabilityPlot = false;

% Top buttons
opts.controlPanelPos    = [0.00 0.82 1.00 0.18];

% Full-width probability strip below buttons
opts.probPanelPos       = [0.00 0.00 0.001 0.001];

% Main lower panels
opts.plotPanelPos       = [0.00 0.00 0.70 0.82];
opts.navigatorPanelPos  = [0.70 0.00 0.30 0.82];

% When the navigator is in a separate figure, keep the probability strip
% in the main review figure and give the navigator figure to the table.
opts.separatePlotPanelPos      = [0.00 0.00 1.00 0.82];
opts.standalonePlotPanelPos    = [0.00 0.00 1.00 1.00];
opts.compactControlPanelPos    = [0.00 0.00 1.00 1.00];
opts.separateProbPanelPos      = [0.00 0.00 0.001 0.001];
opts.separateNavigatorPanelPos = [0.00 0.00 1.00 1.00];
opts.separateNavigatorTablePosition = [0.025 0.155 0.950 0.555];

% Axes inside left plot panel only
opts.axTimePos = [0.08 0.08 0.48 0.86];
opts.axGfpPos  = [0.62 0.73 0.34 0.15];
opts.axMapPos  = [0.56 0.05 0.41 0.60];

% Candidate table fills right panel
opts.navigatorTablePosition = [0.025 0.155 0.950 0.555];
opts.navigatorTableFontSize = 9;
opts.navigatorColumnWidth = {44, 68, 68, 68, 62, 62, 54, 62, 62, 70, 54, 42, 70, 78, 72, 58, 60, 50, 58, 110, 86, 58, 92};
opts.navigatorDecimalDigits = 2;
opts.navigatorAutoFbFilterOptions = {'All', 'auto-spike', 'auto-spike outliers', 'review', 'hard-FP', 'auto-no-spike', 'human-spike', 'human-no-spike'};
opts.navigatorAutoFbFilter = 'All';
opts.navigatorRegionFilter = 'All regions';
opts.navigatorHelpPosition = [0.025 0.035 0.950 0.080];
opts.navigatorHelpFontSize = 8;
opts.navigatorHelpText = { ...
    'Time is the active/export time. Candidate, GFP peak, and spike onset use the same mne-browse/raw-start clock.'; ...
    'Onset is estimated backward from the GFP peak; low-confidence estimates fall back to GFP. Dup marks merged/near-duplicate events.'; ...
    'Filter editing: arrow keys edit text while the box has focus. Press Enter to apply, then click outside to resume reviewer shortcuts.'};
opts.navigatorGlossaryFile = fullfile(opts.step6OutDir, ...
    'Interactive_Review_Terminology.csv');
opts.navigatorVisibleColumns = { ...
    'Event','Time','Model p','Spike','Artifact','Classic','Transient', ...
    'Template','Region','Focal','Extent %','Nact','Auto label','Dup','Review'};
opts.navigatorVisibleColumnsFile = fullfile(opts.step6OutDir, ...
    'Interactive_Review_Visible_Columns.mat');

% Plot x-axis can show either the real MEG recording time or the centered
% event window. Calculations still use the centered event window internally.
opts.timeAxisDisplayOptions = {'MEG time', 'Relative'};
opts.timeAxisDisplayType = 'MEG time';
opts.snapToGfpPeakDefault = false; % backward compatibility
opts.eventTimingModeOptions = {'Candidate time','GFP peak','Spike onset'};
opts.eventTimingModeDefault = '';
opts.onsetBaselineSec = [-0.200 -0.120]; % relative to GFP peak
opts.onsetSearchSec = [-0.120 -0.005];   % relative to GFP peak
opts.onsetThresholdMad = 3.0;
opts.onsetSustainMad = 2.0;
opts.onsetSustainMs = 10;
opts.onsetSmoothMs = 10;
opts.onsetMinPeakFraction = 0.10;
opts.onsetMinSnr = 3.0;
opts.mergeDuplicateTimepointsDefault = false;
opts.showMergedDuplicatesDefault = false;
opts.snapDedupWindowMs = 100;
opts.headlessAutoExport = false;
opts.autoExportRefreshScores = false;
opts.autoExportBaseMat = '';
opts.autoExportListLabel = 'quick_auto_spike';
opts.autoSpikeUseProb = true;
opts.autoSpikeProbMin = 0.80;
opts.autoSpikeUseScore = false;
opts.autoSpikeScoreMin = 0.70;
opts.autoSpikeUseArtifact = false;
opts.autoSpikeArtifactMax = 0.30;
opts.autoSpikeUseTemplate = false;
opts.autoSpikeTemplateMin = 0.60;
opts.autoSpikeUseFocality = false;
opts.autoSpikeFocalityMin = 0.40;
opts.autoSpikeUseAid = false;
opts.autoSpikeAidMin = 0.70;
opts.autoSpikeUseClassic = false;
opts.autoSpikeClassicMin = 0.60;
opts.autoSpikeUseTransient = false;
opts.autoSpikeTransientMin = 0.60;
opts.autoSpikeUseExtent = false;
opts.autoSpikeExtentMax = 0.35;   % fieldExtentFrac, shown as percent in the UI
% opts.navigatorColumnWidth = {35, 75, 75, 105, 110};
% opts.navigatorColumnWidth = {28, 60, 55, 75, 80};

% Probability strip display
opts.probNavigatorBarWidth = 0.25;
opts.probNavigatorXLabelEvery = 5;     % show every nth candidate label
opts.probNavigatorXTickRotation = 90;
opts.probNavigatorEdgeColor = [0.10 0.10 0.10];
opts.probNavigatorLineWidth = 0.20;
opts.probNavigatorShowThreshold = true;

%% ---- Improved review display options -----------------------------------

% Load MEG, EEG, ECG and triggers for visual inspection.
opts.reviewLoadChannels = 'all';
opts.eegChannelMap = {}; % Optional {electrode name, FIF channel label} pairs.

% Main left time-course panel / montage.
% Press v in the GUI to cycle forward, Shift+V to cycle backward.
% The dropdown is populated from the full MCW/Neuromag montage list below.
opts.timeCourseSensorType = 'MAGONLY-EEG';
opts.timeCourseMontages = { ...
    'MAGONLY-EEG', ...
    'MAGONLY', ...
    'Bipolar-NegativeUp', ...
    'EEG MCW montage NegativeUp', ...
    'Transverse_NegativeUp', ...
    'EKG', ...
    'EOG', ...
    'EEG', ...
    'Artifacts', ...
    'Vertex', ...
    'Left-temporal', ...
    'Right-temporal', ...
    'Left-parietal', ...
    'Right-parietal', ...
    'Left-occipital', ...
    'Right-occipital', ...
    'Left-frontal', ...
    'Right-frontal', ...
    'EEG1-32', ...
    'EEG33-64', ...
    'EEG65-96', ...
    'EEG97-128', ...
    'MEG01-04', ...
    'MEG05-08', ...
    'MEG09-12', ...
    'MEG13-16', ...
    'MEG17-20', ...
    'MEG21-24', ...
    'MEG25-26', ...
    'GRAD 01-07', ...
    'GRAD 08-14', ...
    'GRAD 15-21', ...
    'GRAD 22-26', ...
    'MAXSHIELD', ...
    'MAXALL', ...
    'GRAD 01-09', ...
    'GRAD 10-18', ...
    'GRAD 19-26', ...
    'EMG', ...
    'EMG-STI-EOG', ...
    'ExG', ...
    'MISC', ...
    'STI', ...
    'EEGMCW tmp montage', ...
    'EEGMCW montage', ...
    'Bipolar_NegativeUp', ...
    '0233Bad', ...
    'MAG-ExG-STI'; ...
    };
opts.timeCourseAppendECGToMontages = false;

% Full named montage definitions. Only channels present in the loaded raw file are plotted.
opts.timeCourseMontageLabels = struct();
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('MAGONLY-EEG')) = { ...
    'MEG0111', 'MEG0121', 'MEG0131', 'MEG0141', 'MEG0211', 'MEG0221', 'MEG0231', 'MEG0241', ...
    'MEG0311', 'MEG0321', 'MEG0331', 'MEG0341', 'MEG0411', 'MEG0421', 'MEG0431', 'MEG0441', ...
    'MEG0511', 'MEG0521', 'MEG0531', 'MEG0541', 'MEG0611', 'MEG0621', 'MEG0631', 'MEG0641', ...
    'MEG0711', 'MEG0721', 'MEG0731', 'MEG0741', 'MEG0811', 'MEG0821', 'MEG0911', 'MEG0921', ...
    'MEG0931', 'MEG0941', 'MEG1011', 'MEG1021', 'MEG1031', 'MEG1041', 'MEG1111', 'MEG1121', ...
    'MEG1131', 'MEG1141', 'MEG1211', 'MEG1221', 'MEG1231', 'MEG1241', 'MEG1311', 'MEG1321', ...
    'MEG1331', 'MEG1341', 'MEG1411', 'MEG1421', 'MEG1431', 'MEG1441', 'MEG1511', 'MEG1521', ...
    'MEG1531', 'MEG1541', 'MEG1611', 'MEG1621', 'MEG1631', 'MEG1641', 'MEG1711', 'MEG1721', ...
    'MEG1731', 'MEG1741', 'MEG1811', 'MEG1821', 'MEG1831', 'MEG1841', 'MEG1911', 'MEG1921', ...
    'MEG1931', 'MEG1941', 'MEG2011', 'MEG2021', 'MEG2031', 'MEG2041', 'MEG2111', 'MEG2121', ...
    'MEG2131', 'MEG2141', 'MEG2211', 'MEG2221', 'MEG2231', 'MEG2241', 'MEG2311', 'MEG2321', ...
    'MEG2331', 'MEG2341', 'MEG2411', 'MEG2421', 'MEG2431', 'MEG2441', 'MEG2511', 'MEG2521', ...
    'MEG2531', 'MEG2541', 'MEG2611', 'MEG2621', 'MEG2631', 'MEG2641', ...
    'EEG008', 'EEG026', 'EEG044', 'EEG057', 'EEG001', 'EEG010', 'EEG028', 'EEG046', ...
    'EEG012', 'EEG030', 'EEG048', 'EEG016', 'EEG034', 'EEG052', 'EEG059', 'EEG003', ...
    'EEG014', 'EEG032', 'EEG050', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('MAGONLY')) = { ...
    'MEG0111', 'MEG0121', 'MEG0131', 'MEG0141', 'MEG0211', 'MEG0221', 'MEG0231', 'MEG0241', ...
    'MEG0311', 'MEG0321', 'MEG0331', 'MEG0341', 'MEG0411', 'MEG0421', 'MEG0431', 'MEG0441', ...
    'MEG0511', 'MEG0521', 'MEG0531', 'MEG0541', 'MEG0611', 'MEG0621', 'MEG0631', 'MEG0641', ...
    'MEG0711', 'MEG0721', 'MEG0731', 'MEG0741', 'MEG0811', 'MEG0821', 'MEG0911', 'MEG0921', ...
    'MEG0931', 'MEG0941', 'MEG1011', 'MEG1021', 'MEG1031', 'MEG1041', 'MEG1111', 'MEG1121', ...
    'MEG1131', 'MEG1141', 'MEG1211', 'MEG1221', 'MEG1231', 'MEG1241', 'MEG1311', 'MEG1321', ...
    'MEG1331', 'MEG1341', 'MEG1411', 'MEG1421', 'MEG1431', 'MEG1441', 'MEG1511', 'MEG1521', ...
    'MEG1531', 'MEG1541', 'MEG1611', 'MEG1621', 'MEG1631', 'MEG1641', 'MEG1711', 'MEG1721', ...
    'MEG1731', 'MEG1741', 'MEG1811', 'MEG1821', 'MEG1831', 'MEG1841', 'MEG1911', 'MEG1921', ...
    'MEG1931', 'MEG1941', 'MEG2011', 'MEG2021', 'MEG2031', 'MEG2041', 'MEG2111', 'MEG2121', ...
    'MEG2131', 'MEG2141', 'MEG2211', 'MEG2221', 'MEG2231', 'MEG2241', 'MEG2311', 'MEG2321', ...
    'MEG2331', 'MEG2341', 'MEG2411', 'MEG2421', 'MEG2431', 'MEG2441', 'MEG2511', 'MEG2521', ...
    'MEG2531', 'MEG2541', 'MEG2611', 'MEG2621', 'MEG2631', 'MEG2641', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('EKG')) = { ...
    'ECG061', 'ECG064', 'ECG063', 'ECG062', 'STI101'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('EOG')) = { ...
    'EOG061', 'EOG062', 'EOG063', 'EOG064', 'STI101'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('EEG')) = { ...
    'EEG001', 'EEG002', 'EEG003', 'EEG004', 'EEG005', 'EEG006', 'EEG007', 'EEG008', ...
    'EEG009', 'EEG010', 'EEG011', 'EEG012', 'EEG013', 'EEG014', 'EEG015', 'EEG016', ...
    'EEG017', 'EEG018', 'EEG019', 'EEG020', 'EEG021', 'EEG022', 'EEG023', 'EEG024', ...
    'EEG025', 'EEG026', 'EEG027', 'EEG028', 'EEG029', 'EEG030', 'EEG031', 'EEG032', ...
    'EEG033', 'EEG034', 'EEG035', 'EEG036', 'EEG037', 'EEG038', 'EEG039', 'EEG040', ...
    'EEG041', 'EEG042', 'EEG043', 'EEG044', 'EEG045', 'EEG046', 'EEG047', 'EEG048', ...
    'EEG049', 'EEG050', 'EEG051', 'EEG052', 'EEG053', 'EEG054', 'EEG055', 'EEG056', ...
    'EEG057', 'EEG058', 'EEG059', 'EEG060', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('Artifacts')) = { ...
    'EOG061', 'EOG062', 'ECG064', 'STI101', 'STI102', 'STI 014'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('Vertex')) = { ...
    'MEG0633', 'MEG0632', 'MEG0423', 'MEG0422', 'MEG0712', 'MEG0713', 'MEG0433', 'MEG0432', ...
    'MEG0742', 'MEG0743', 'MEG1822', 'MEG1823', 'MEG1043', 'MEG1042', 'MEG1112', 'MEG1113', ...
    'MEG0722', 'MEG0723', 'MEG1142', 'MEG1143', 'MEG0732', 'MEG0733', 'MEG2212', 'MEG2213', ...
    'MEG0631', 'MEG0421', 'MEG0711', 'MEG0431', 'MEG0741', 'MEG1821', 'MEG1041', 'MEG1111', ...
    'MEG0721', 'MEG1141', 'MEG0731', 'MEG2211', 'STI101', 'STI102', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('Left-temporal')) = { ...
    'MEG0223', 'MEG0222', 'MEG0212', 'MEG0213', 'MEG0133', 'MEG0132', 'MEG0112', 'MEG0113', ...
    'MEG0233', 'MEG0232', 'MEG0243', 'MEG0242', 'MEG1512', 'MEG1513', 'MEG0143', 'MEG0142', ...
    'MEG1623', 'MEG1622', 'MEG1613', 'MEG1612', 'MEG1523', 'MEG1522', 'MEG1543', 'MEG1542', ...
    'MEG1533', 'MEG1532', 'MEG0221', 'MEG0211', 'MEG0131', 'MEG0111', 'MEG0231', 'MEG0241', ...
    'MEG1511', 'MEG0141', 'MEG1621', 'MEG1611', 'MEG1521', 'MEG1541', 'MEG1531', 'STI101', ...
    'STI102', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('Right-temporal')) = { ...
    'MEG1312', 'MEG1313', 'MEG1323', 'MEG1322', 'MEG1442', 'MEG1443', 'MEG1423', 'MEG1422', ...
    'MEG1342', 'MEG1343', 'MEG1333', 'MEG1332', 'MEG2612', 'MEG2613', 'MEG1433', 'MEG1432', ...
    'MEG2413', 'MEG2412', 'MEG2422', 'MEG2423', 'MEG2642', 'MEG2643', 'MEG2623', 'MEG2622', ...
    'MEG2633', 'MEG2632', 'MEG1311', 'MEG1321', 'MEG1441', 'MEG1421', 'MEG1341', 'MEG1331', ...
    'MEG2611', 'MEG1431', 'MEG2411', 'MEG2421', 'MEG2641', 'MEG2621', 'MEG2631', 'STI101', ...
    'STI102', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('Left-parietal')) = { ...
    'MEG0633', 'MEG0632', 'MEG0423', 'MEG0422', 'MEG0412', 'MEG0413', 'MEG0712', 'MEG0713', ...
    'MEG0433', 'MEG0432', 'MEG0442', 'MEG0443', 'MEG0742', 'MEG0743', 'MEG1822', 'MEG1823', ...
    'MEG1813', 'MEG1812', 'MEG1832', 'MEG1833', 'MEG1843', 'MEG1842', 'MEG1632', 'MEG1633', ...
    'MEG2013', 'MEG2012', 'MEG0631', 'MEG0421', 'MEG0411', 'MEG0711', 'MEG0431', 'MEG0441', ...
    'MEG0741', 'MEG1821', 'MEG1811', 'MEG1831', 'MEG1841', 'MEG1631', 'MEG2011', 'STI101', ...
    'STI102', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('Right-parietal')) = { ...
    'MEG1043', 'MEG1042', 'MEG1112', 'MEG1113', 'MEG1123', 'MEG1122', 'MEG0722', 'MEG0723', ...
    'MEG1142', 'MEG1143', 'MEG1133', 'MEG1132', 'MEG0732', 'MEG0733', 'MEG2212', 'MEG2213', ...
    'MEG2223', 'MEG2222', 'MEG2242', 'MEG2243', 'MEG2232', 'MEG2233', 'MEG2442', 'MEG2443', ...
    'MEG2023', 'MEG2022', 'MEG1041', 'MEG1111', 'MEG1121', 'MEG0721', 'MEG1141', 'MEG1131', ...
    'MEG0731', 'MEG2211', 'MEG2221', 'MEG2241', 'MEG2231', 'MEG2441', 'MEG2021', 'STI101', ...
    'STI102', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('Left-occipital')) = { ...
    'MEG2042', 'MEG2043', 'MEG1913', 'MEG1912', 'MEG2113', 'MEG2112', 'MEG1922', 'MEG1923', ...
    'MEG1942', 'MEG1943', 'MEG1642', 'MEG1643', 'MEG1933', 'MEG1932', 'MEG1733', 'MEG1732', ...
    'MEG1723', 'MEG1722', 'MEG2143', 'MEG2142', 'MEG1742', 'MEG1743', 'MEG1712', 'MEG1713', ...
    'MEG2041', 'MEG1911', 'MEG2111', 'MEG1921', 'MEG1941', 'MEG1641', 'MEG1931', 'MEG1731', ...
    'MEG1721', 'MEG2141', 'MEG1741', 'MEG1711', 'STI101', 'STI102', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('Right-occipital')) = { ...
    'MEG2032', 'MEG2033', 'MEG2313', 'MEG2312', 'MEG2342', 'MEG2343', 'MEG2322', 'MEG2323', ...
    'MEG2433', 'MEG2432', 'MEG2122', 'MEG2123', 'MEG2333', 'MEG2332', 'MEG2513', 'MEG2512', ...
    'MEG2523', 'MEG2522', 'MEG2133', 'MEG2132', 'MEG2542', 'MEG2543', 'MEG2532', 'MEG2533', ...
    'MEG2031', 'MEG2311', 'MEG2341', 'MEG2321', 'MEG2431', 'MEG2121', 'MEG2331', 'MEG2511', ...
    'MEG2521', 'MEG2131', 'MEG2541', 'MEG2531', 'STI101', 'STI102', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('Left-frontal')) = { ...
    'MEG0522', 'MEG0523', 'MEG0512', 'MEG0513', 'MEG0312', 'MEG0313', 'MEG0342', 'MEG0343', ...
    'MEG0122', 'MEG0123', 'MEG0822', 'MEG0823', 'MEG0533', 'MEG0532', 'MEG0543', 'MEG0542', ...
    'MEG0322', 'MEG0323', 'MEG0612', 'MEG0613', 'MEG0333', 'MEG0332', 'MEG0622', 'MEG0623', ...
    'MEG0643', 'MEG0642', 'MEG0521', 'MEG0511', 'MEG0311', 'MEG0341', 'MEG0121', 'MEG0821', ...
    'MEG0531', 'MEG0541', 'MEG0321', 'MEG0611', 'MEG0331', 'MEG0621', 'MEG0641', 'STI101', ...
    'STI102', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('Right-frontal')) = { ...
    'MEG0813', 'MEG0812', 'MEG0912', 'MEG0913', 'MEG0922', 'MEG0923', 'MEG1212', 'MEG1213', ...
    'MEG1223', 'MEG1222', 'MEG1412', 'MEG1413', 'MEG0943', 'MEG0942', 'MEG0933', 'MEG0932', ...
    'MEG1232', 'MEG1233', 'MEG1012', 'MEG1013', 'MEG1022', 'MEG1023', 'MEG1243', 'MEG1242', ...
    'MEG1033', 'MEG1032', 'MEG0811', 'MEG0911', 'MEG0921', 'MEG1211', 'MEG1221', 'MEG1411', ...
    'MEG0941', 'MEG0931', 'MEG1231', 'MEG1011', 'MEG1021', 'MEG1241', 'MEG1031', 'STI101', ...
    'STI102', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('EEG1-32')) = { ...
    'EEG001', 'EEG002', 'EEG003', 'EEG004', 'EEG005', 'EEG006', 'EEG007', 'EEG008', ...
    'EEG009', 'EEG010', 'EEG011', 'EEG012', 'EEG013', 'EEG014', 'EEG015', 'EEG016', ...
    'EEG017', 'EEG018', 'EEG019', 'EEG020', 'EEG021', 'EEG022', 'EEG023', 'EEG024', ...
    'EEG025', 'EEG026', 'EEG027', 'EEG028', 'EEG029', 'EEG030', 'EEG031', 'EEG032', ...
    'STI101', 'STI102', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('EEG33-64')) = { ...
    'EEG033', 'EEG034', 'EEG035', 'EEG036', 'EEG037', 'EEG038', 'EEG039', 'EEG040', ...
    'EEG041', 'EEG042', 'EEG043', 'EEG044', 'EEG045', 'EEG046', 'EEG047', 'EEG048', ...
    'EEG049', 'EEG050', 'EEG051', 'EEG052', 'EEG053', 'EEG054', 'EEG055', 'EEG056', ...
    'EEG057', 'EEG058', 'EEG059', 'EEG060', 'EEG061', 'EEG062', 'EEG063', 'EEG064', ...
    'STI101', 'STI102', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('EEG65-96')) = { ...
    'EEG065', 'EEG066', 'EEG067', 'EEG068', 'EEG069', 'EEG070', 'EEG071', 'EEG072', ...
    'EEG073', 'EEG074', 'EEG075', 'EEG076', 'EEG077', 'EEG078', 'EEG079', 'EEG080', ...
    'EEG081', 'EEG082', 'EEG083', 'EEG084', 'EEG085', 'EEG086', 'EEG087', 'EEG088', ...
    'EEG089', 'EEG090', 'EEG091', 'EEG092', 'EEG093', 'EEG094', 'EEG095', 'EEG096', ...
    'STI101', 'STI102', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('EEG97-128')) = { ...
    'EEG097', 'EEG098', 'EEG099', 'EEG100', 'EEG101', 'EEG102', 'EEG103', 'EEG104', ...
    'EEG105', 'EEG106', 'EEG107', 'EEG108', 'EEG109', 'EEG110', 'EEG111', 'EEG112', ...
    'EEG113', 'EEG114', 'EEG115', 'EEG116', 'EEG117', 'EEG118', 'EEG119', 'EEG120', ...
    'EEG121', 'EEG122', 'EEG123', 'EEG124', 'EEG125', 'EEG126', 'EEG127', 'EEG128', ...
    'STI101', 'STI102', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('MEG01-04')) = { ...
    'MEG0112', 'MEG0113', 'MEG0122', 'MEG0123', 'MEG0132', 'MEG0133', 'MEG0142', 'MEG0143', ...
    'MEG0212', 'MEG0213', 'MEG0222', 'MEG0223', 'MEG0232', 'MEG0233', 'MEG0242', 'MEG0243', ...
    'MEG0312', 'MEG0313', 'MEG0322', 'MEG0323', 'MEG0332', 'MEG0333', 'MEG0342', 'MEG0343', ...
    'MEG0412', 'MEG0413', 'MEG0422', 'MEG0423', 'MEG0432', 'MEG0433', 'MEG0442', 'MEG0443', ...
    'MEG0111', 'MEG0121', 'MEG0131', 'MEG0141', 'MEG0211', 'MEG0221', 'MEG0231', 'MEG0241', ...
    'MEG0311', 'MEG0321', 'MEG0331', 'MEG0341', 'MEG0411', 'MEG0421', 'MEG0431', 'MEG0441'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('MEG05-08')) = { ...
    'MEG0512', 'MEG0513', 'MEG0522', 'MEG0523', 'MEG0532', 'MEG0533', 'MEG0542', 'MEG0543', ...
    'MEG0612', 'MEG0613', 'MEG0622', 'MEG0623', 'MEG0632', 'MEG0633', 'MEG0642', 'MEG0643', ...
    'MEG0712', 'MEG0713', 'MEG0722', 'MEG0723', 'MEG0732', 'MEG0733', 'MEG0742', 'MEG0743', ...
    'MEG0812', 'MEG0813', 'MEG0822', 'MEG0823', 'MEG9001', 'MEG9002', 'MEG9003', 'MEG9004', ...
    'MEG0511', 'MEG0521', 'MEG0531', 'MEG0541', 'MEG0611', 'MEG0621', 'MEG0631', 'MEG0641', ...
    'MEG0711', 'MEG0721', 'MEG0731', 'MEG0741', 'MEG0811', 'MEG0821', 'MEG9001', 'MEG9002'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('MEG09-12')) = { ...
    'MEG0912', 'MEG0913', 'MEG0922', 'MEG0923', 'MEG0932', 'MEG0933', 'MEG0942', 'MEG0943', ...
    'MEG1012', 'MEG1013', 'MEG1022', 'MEG1023', 'MEG1032', 'MEG1033', 'MEG1042', 'MEG1043', ...
    'MEG1112', 'MEG1113', 'MEG1122', 'MEG1123', 'MEG1132', 'MEG1133', 'MEG1142', 'MEG1143', ...
    'MEG1212', 'MEG1213', 'MEG1222', 'MEG1223', 'MEG1232', 'MEG1233', 'MEG1242', 'MEG1243', ...
    'MEG0911', 'MEG0921', 'MEG0931', 'MEG0941', 'MEG1011', 'MEG1021', 'MEG1031', 'MEG1041', ...
    'MEG1111', 'MEG1121', 'MEG1131', 'MEG1141', 'MEG1211', 'MEG1221', 'MEG1231', 'MEG1241'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('MEG13-16')) = { ...
    'MEG1312', 'MEG1313', 'MEG1322', 'MEG1323', 'MEG1332', 'MEG1333', 'MEG1342', 'MEG1343', ...
    'MEG1412', 'MEG1413', 'MEG1422', 'MEG1423', 'MEG1432', 'MEG1433', 'MEG1442', 'MEG1443', ...
    'MEG1512', 'MEG1513', 'MEG1522', 'MEG1523', 'MEG1532', 'MEG1533', 'MEG1542', 'MEG1543', ...
    'MEG1612', 'MEG1613', 'MEG1622', 'MEG1623', 'MEG1632', 'MEG1633', 'MEG1642', 'MEG1643', ...
    'MEG1311', 'MEG1321', 'MEG1331', 'MEG1341', 'MEG1411', 'MEG1421', 'MEG1431', 'MEG1441', ...
    'MEG1511', 'MEG1521', 'MEG1531', 'MEG1541', 'MEG1611', 'MEG1621', 'MEG1631', 'MEG1641'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('MEG17-20')) = { ...
    'MEG1712', 'MEG1713', 'MEG1722', 'MEG1723', 'MEG1732', 'MEG1733', 'MEG1742', 'MEG1743', ...
    'MEG1812', 'MEG1813', 'MEG1822', 'MEG1823', 'MEG1832', 'MEG1833', 'MEG1842', 'MEG1843', ...
    'MEG1912', 'MEG1913', 'MEG1922', 'MEG1923', 'MEG1932', 'MEG1933', 'MEG1942', 'MEG1943', ...
    'MEG2012', 'MEG2013', 'MEG2022', 'MEG2023', 'MEG2032', 'MEG2033', 'MEG2042', 'MEG2043', ...
    'MEG1711', 'MEG1721', 'MEG1731', 'MEG1741', 'MEG1811', 'MEG1821', 'MEG1831', 'MEG1841', ...
    'MEG1911', 'MEG1921', 'MEG1931', 'MEG1941', 'MEG2011', 'MEG2021', 'MEG2031', 'MEG2041'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('MEG21-24')) = { ...
    'MEG2112', 'MEG2113', 'MEG2122', 'MEG2123', 'MEG2132', 'MEG2133', 'MEG2142', 'MEG2143', ...
    'MEG2212', 'MEG2213', 'MEG2222', 'MEG2223', 'MEG2232', 'MEG2233', 'MEG2242', 'MEG2243', ...
    'MEG2312', 'MEG2313', 'MEG2322', 'MEG2323', 'MEG2332', 'MEG2333', 'MEG2342', 'MEG2343', ...
    'MEG2412', 'MEG2413', 'MEG2422', 'MEG2423', 'MEG2432', 'MEG2433', 'MEG2442', 'MEG2443', ...
    'MEG2111', 'MEG2121', 'MEG2131', 'MEG2141', 'MEG2211', 'MEG2221', 'MEG2231', 'MEG2241', ...
    'MEG2311', 'MEG2321', 'MEG2331', 'MEG2341', 'MEG2411', 'MEG2421', 'MEG2431', 'MEG2441'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('MEG25-26')) = { ...
    'MEG2512', 'MEG2513', 'MEG2522', 'MEG2523', 'MEG2532', 'MEG2533', 'MEG2542', 'MEG2543', ...
    'MEG2612', 'MEG2613', 'MEG2622', 'MEG2623', 'MEG2632', 'MEG2633', 'MEG2642', 'MEG2643', ...
    'MEG9001', 'MEG9002', 'MEG9003', 'MEG9004', 'MEG9005', 'MEG9006', 'MEG9007', 'MEG9008', ...
    'MEG9001', 'MEG9002', 'MEG9003', 'MEG9004', 'MEG9005', 'MEG9006', 'MEG9007', 'MEG9008', ...
    'MEG2511', 'MEG2521', 'MEG2531', 'MEG2541', 'MEG2611', 'MEG2621', 'MEG2631', 'MEG2641', ...
    'MEG9001', 'MEG9002', 'MEG9003', 'MEG9004', 'MEG9005', 'MEG9006', 'MEG9007', 'MEG9008'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('GRAD 01-07')) = { ...
    'MEG0112', 'MEG0113', 'MEG0122', 'MEG0123', 'MEG0132', 'MEG0133', 'MEG0142', 'MEG0143', ...
    'MEG0212', 'MEG0213', 'MEG0222', 'MEG0223', 'MEG0232', 'MEG0233', 'MEG0242', 'MEG0243', ...
    'MEG0312', 'MEG0313', 'MEG0322', 'MEG0323', 'MEG0332', 'MEG0333', 'MEG0342', 'MEG0343', ...
    'MEG0412', 'MEG0413', 'MEG0422', 'MEG0423', 'MEG0432', 'MEG0433', 'MEG0442', 'MEG0443', ...
    'MEG0512', 'MEG0513', 'MEG0522', 'MEG0523', 'MEG0532', 'MEG0533', 'MEG0542', 'MEG0543', ...
    'MEG0612', 'MEG0613', 'MEG0622', 'MEG0623', 'MEG0632', 'MEG0633', 'MEG0642', 'MEG0643', ...
    'MEG0712', 'MEG0713', 'MEG0722', 'MEG0723', 'MEG0732', 'MEG0733', 'MEG0742', 'MEG0743'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('GRAD 08-14')) = { ...
    'MEG0812', 'MEG0813', 'MEG0822', 'MEG0823', 'MEG0912', 'MEG0913', 'MEG0922', 'MEG0923', ...
    'MEG0932', 'MEG0933', 'MEG0942', 'MEG0943', 'MEG1012', 'MEG1013', 'MEG1022', 'MEG1023', ...
    'MEG1032', 'MEG1033', 'MEG1042', 'MEG1043', 'MEG1112', 'MEG1113', 'MEG1122', 'MEG1123', ...
    'MEG1132', 'MEG1133', 'MEG1142', 'MEG1143', 'MEG1212', 'MEG1213', 'MEG1222', 'MEG1223', ...
    'MEG1232', 'MEG1233', 'MEG1242', 'MEG1243', 'MEG1312', 'MEG1313', 'MEG1322', 'MEG1323', ...
    'MEG1332', 'MEG1333', 'MEG1342', 'MEG1343', 'MEG1412', 'MEG1413', 'MEG1422', 'MEG1423', ...
    'MEG1432', 'MEG1433', 'MEG1442', 'MEG1443'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('GRAD 15-21')) = { ...
    'MEG1512', 'MEG1513', 'MEG1522', 'MEG1523', 'MEG1532', 'MEG1533', 'MEG1542', 'MEG1543', ...
    'MEG1612', 'MEG1613', 'MEG1622', 'MEG1623', 'MEG1632', 'MEG1633', 'MEG1642', 'MEG1643', ...
    'MEG1712', 'MEG1713', 'MEG1722', 'MEG1723', 'MEG1732', 'MEG1733', 'MEG1742', 'MEG1743', ...
    'MEG1812', 'MEG1813', 'MEG1822', 'MEG1823', 'MEG1832', 'MEG1833', 'MEG1842', 'MEG1843', ...
    'MEG1912', 'MEG1913', 'MEG1922', 'MEG1923', 'MEG1932', 'MEG1933', 'MEG1942', 'MEG1943', ...
    'MEG2012', 'MEG2013', 'MEG2022', 'MEG2023', 'MEG2032', 'MEG2033', 'MEG2042', 'MEG2043', ...
    'MEG2112', 'MEG2113', 'MEG2122', 'MEG2123', 'MEG2132', 'MEG2133', 'MEG2142', 'MEG2143'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('GRAD 22-26')) = { ...
    'MEG2212', 'MEG2213', 'MEG2222', 'MEG2223', 'MEG2232', 'MEG2233', 'MEG2242', 'MEG2243', ...
    'MEG2312', 'MEG2313', 'MEG2322', 'MEG2323', 'MEG2332', 'MEG2333', 'MEG2342', 'MEG2343', ...
    'MEG2412', 'MEG2413', 'MEG2422', 'MEG2423', 'MEG2432', 'MEG2433', 'MEG2442', 'MEG2443', ...
    'MEG2512', 'MEG2513', 'MEG2522', 'MEG2523', 'MEG2532', 'MEG2533', 'MEG2542', 'MEG2543', ...
    'MEG2612', 'MEG2613', 'MEG2622', 'MEG2623', 'MEG2632', 'MEG2633', 'MEG2642', 'MEG2643'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('MAXSHIELD')) = { ...
    'MISC201', 'MISC202', 'MISC203', 'MISC204', 'MISC205', 'MISC206', 'MISC301', 'MISC302', ...
    'MISC303', 'MISC304', 'MISC305', 'MISC306', 'STI101', 'STI201', 'STI301'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('MAXALL')) = { ...
    'MISC201', 'MISC202', 'MISC203', 'MISC204', 'MISC205', 'MISC206', 'MISC301', 'MISC302', ...
    'MISC303', 'MISC304', 'MISC305', 'MISC306', 'MEG0211', 'MEG0221', 'MEG0231', 'MEG0241', ...
    'MEG1311', 'MEG1321', 'MEG1331', 'MEG1341', 'MEG2111', 'MEG2121', 'MEG2131', 'MEG2141', ...
    'MEG0811', 'MEG0821', 'MEG0711', 'MEG0721', 'MEG0731', 'MEG0741', 'STI101', 'STI201', ...
    'STI301'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('GRAD 01-09')) = { ...
    'MEG0112', 'MEG0113', 'MEG0122', 'MEG0123', 'MEG0132', 'MEG0133', 'MEG0142', 'MEG0143', ...
    'MEG0212', 'MEG0213', 'MEG0222', 'MEG0223', 'MEG0232', 'MEG0233', 'MEG0242', 'MEG0243', ...
    'MEG0312', 'MEG0313', 'MEG0322', 'MEG0323', 'MEG0332', 'MEG0333', 'MEG0342', 'MEG0343', ...
    'MEG0412', 'MEG0413', 'MEG0422', 'MEG0423', 'MEG0432', 'MEG0433', 'MEG0442', 'MEG0443', ...
    'MEG0512', 'MEG0513', 'MEG0522', 'MEG0523', 'MEG0532', 'MEG0533', 'MEG0542', 'MEG0543', ...
    'MEG0612', 'MEG0613', 'MEG0622', 'MEG0623', 'MEG0632', 'MEG0633', 'MEG0642', 'MEG0643', ...
    'MEG0712', 'MEG0713', 'MEG0722', 'MEG0723', 'MEG0732', 'MEG0733', 'MEG0742', 'MEG0743', ...
    'MEG0812', 'MEG0813', 'MEG0822', 'MEG0823', 'MEG0912', 'MEG0913', 'MEG0922', 'MEG0923', ...
    'MEG0932', 'MEG0933', 'MEG0942', 'MEG0943'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('GRAD 10-18')) = { ...
    'MEG1012', 'MEG1013', 'MEG1022', 'MEG1023', 'MEG1032', 'MEG1033', 'MEG1042', 'MEG1043', ...
    'MEG1112', 'MEG1113', 'MEG1122', 'MEG1123', 'MEG1132', 'MEG1133', 'MEG1142', 'MEG1143', ...
    'MEG1212', 'MEG1213', 'MEG1222', 'MEG1223', 'MEG1232', 'MEG1233', 'MEG1242', 'MEG1243', ...
    'MEG1312', 'MEG1313', 'MEG1322', 'MEG1323', 'MEG1332', 'MEG1333', 'MEG1342', 'MEG1343', ...
    'MEG1412', 'MEG1413', 'MEG1422', 'MEG1423', 'MEG1432', 'MEG1433', 'MEG1442', 'MEG1443', ...
    'MEG1512', 'MEG1513', 'MEG1522', 'MEG1523', 'MEG1532', 'MEG1533', 'MEG1542', 'MEG1543', ...
    'MEG1612', 'MEG1613', 'MEG1622', 'MEG1623', 'MEG1632', 'MEG1633', 'MEG1642', 'MEG1643', ...
    'MEG1712', 'MEG1713', 'MEG1722', 'MEG1723', 'MEG1732', 'MEG1733', 'MEG1742', 'MEG1743', ...
    'MEG1812', 'MEG1813', 'MEG1822', 'MEG1823', 'MEG1832', 'MEG1833', 'MEG1842', 'MEG1843'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('GRAD 19-26')) = { ...
    'MEG1912', 'MEG1913', 'MEG1922', 'MEG1923', 'MEG1932', 'MEG1933', 'MEG1942', 'MEG1943', ...
    'MEG2012', 'MEG2013', 'MEG2022', 'MEG2023', 'MEG2032', 'MEG2033', 'MEG2042', 'MEG2043', ...
    'MEG2112', 'MEG2113', 'MEG2122', 'MEG2123', 'MEG2132', 'MEG2133', 'MEG2142', 'MEG2143', ...
    'MEG2212', 'MEG2213', 'MEG2222', 'MEG2223', 'MEG2232', 'MEG2233', 'MEG2242', 'MEG2243', ...
    'MEG2312', 'MEG2313', 'MEG2322', 'MEG2323', 'MEG2332', 'MEG2333', 'MEG2342', 'MEG2343', ...
    'MEG2412', 'MEG2413', 'MEG2422', 'MEG2423', 'MEG2432', 'MEG2433', 'MEG2442', 'MEG2443', ...
    'MEG2512', 'MEG2513', 'MEG2522', 'MEG2523', 'MEG2532', 'MEG2533', 'MEG2542', 'MEG2543', ...
    'MEG2612', 'MEG2613', 'MEG2622', 'MEG2623', 'MEG2632', 'MEG2633', 'MEG2642', 'MEG2643'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('EMG')) = { ...
    'EMG061', 'EMG062', 'EMG063', 'EMG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('EMG-STI-EOG')) = { ...
    'EOG061', 'EOG062', 'EOG063', 'EOG064', 'EMG061', 'EMG062', 'EMG063', 'EMG064', ...
    'STI101', 'STI102'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('ExG')) = { ...
    'EOG061', 'EOG062', 'ECG063', 'EMG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('MISC')) = { ...
    'MISC 001', 'MISC 002', 'MISC 003', 'MISC 004', 'MISC 005', 'MISC 006', 'MISC 007', 'MISC 008', ...
    'MISC 009', 'MISC 010', 'MISC 011', 'MISC 012', 'MISC 013', 'MISC 014', 'MISC 015', 'MISC 016'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('STI')) = { ...
    'STI101', 'STI102', 'STI201', 'STI 014'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('EEGMCW tmp montage')) = { ...
    'EEG008', 'EEG026', 'EEG044', 'EEG057', 'EEG001', 'EEG010', 'EEG046', 'EEG012', ...
    'EEG030', 'EEG048', 'EEG016', 'EEG034', 'EEG052', 'EEG059', 'EEG003', 'EEG014', ...
    'EEG032', 'EEG050', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('EEGMCW montage')) = { ...
    'EEG008', 'EEG026', 'EEG044', 'EEG057', 'EEG001', 'EEG010', 'EEG028', 'EEG046', ...
    'EEG012', 'EEG030', 'EEG048', 'EEG016', 'EEG034', 'EEG052', 'EEG059', 'EEG003', ...
    'EEG014', 'EEG032', 'EEG050', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('Bipolar_NegativeUp')) = { ...
    'Fp1-F3', 'F3-C3', 'C3-P3', 'P3-O1', 'Fp2-F4', 'F4-C4', 'C4-P4', 'P4-O2', ...
    'Fp1-F7', 'F7-T7', 'T7-P7', 'P7-O1', 'Fp2-F8', 'F8-T8', 'T8-P8', 'P8-O2', ...
    'Fz-Cz', 'Cz-Pz', 'ECG064', 'STI 014', 'STI101', 'STI102'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('0233Bad')) = { ...
    'MEG0233', 'MEG0232', 'MEG0242', 'MEG0243', 'MEG0442', 'MEG0443', 'MEG0222', 'MEG0223', ...
    'MEG0212', 'MEG0213', 'MEG1622', 'MEG1623', 'MEG1612', 'MEG1613', 'MEG1812', 'MEG1813', ...
    'MEG0412', 'MEG0413', 'MEG0231', 'MEG0241', 'MEG0441', 'MEG0221', 'MEG0211', 'MEG0411', ...
    'MEG1611', 'MEG1621', 'MEG1811', 'MEG1823', 'MEG1822', 'MEG1821'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('MAG-ExG-STI')) = { ...
    'MEG0111', 'MEG0121', 'MEG0131', 'MEG0141', 'MEG0211', 'MEG0221', 'MEG0231', 'MEG0241', ...
    'MEG0311', 'MEG0321', 'MEG0331', 'MEG0341', 'MEG0411', 'MEG0421', 'MEG0431', 'MEG0441', ...
    'MEG0511', 'MEG0521', 'MEG0531', 'MEG0541', 'MEG0611', 'MEG0621', 'MEG0631', 'MEG0641', ...
    'MEG0711', 'MEG0721', 'MEG0731', 'MEG0741', 'MEG0811', 'MEG0821', 'MEG0911', 'MEG0921', ...
    'MEG0931', 'MEG0941', 'MEG1011', 'MEG1021', 'MEG1031', 'MEG1041', 'MEG1111', 'MEG1121', ...
    'MEG1131', 'MEG1141', 'MEG1211', 'MEG1221', 'MEG1231', 'MEG1241', 'MEG1311', 'MEG1321', ...
    'MEG1331', 'MEG1341', 'MEG1411', 'MEG1421', 'MEG1431', 'MEG1441', 'MEG1511', 'MEG1521', ...
    'MEG1531', 'MEG1541', 'MEG1611', 'MEG1621', 'MEG1631', 'MEG1641', 'MEG1711', 'MEG1721', ...
    'MEG1731', 'MEG1741', 'MEG1811', 'MEG1821', 'MEG1831', 'MEG1841', 'MEG1911', 'MEG1921', ...
    'MEG1931', 'MEG1941', 'MEG2011', 'MEG2021', 'MEG2031', 'MEG2041', 'MEG2111', 'MEG2121', ...
    'MEG2131', 'MEG2141', 'MEG2211', 'MEG2221', 'MEG2231', 'MEG2241', 'MEG2311', 'MEG2321', ...
    'MEG2331', 'MEG2341', 'MEG2411', 'MEG2421', 'MEG2431', 'MEG2441', 'MEG2511', 'MEG2521', ...
    'MEG2531', 'MEG2541', 'MEG2611', 'MEG2621', 'MEG2631', 'MEG2641', 'ECG064', 'EMG062', ...
    'EMG063', 'EOG061', 'EOG062', 'STI101', 'STI102'; ...
    };

% Explicit Neuromag magnetometer montages for the left time-course panel.
% Edit these lists if your lab uses a preferred clinical montage definition.
opts.timeCourseMontageLabels.vertex = { ...
    'MEG0411','MEG0421','MEG0431', ...
    'MEG0631','MEG0711','MEG0721', ...
    'MEG1041','MEG1111','MEG1121', ...
    'MEG1131','MEG1141'};

opts.timeCourseMontageLabels.left_temporal = { ...
    'MEG0111','MEG0121','MEG0131', ...
    'MEG0211','MEG0221','MEG0231','MEG0241', ...
    'MEG0311','MEG0321','MEG0331','MEG0341', ...
    'MEG1511','MEG1521','MEG1531','MEG1541', ...
    'MEG1611','MEG1621','MEG1631','MEG1641'};

opts.timeCourseMontageLabels.right_temporal = { ...
    'MEG1311','MEG1321','MEG1331','MEG1341', ...
    'MEG1411','MEG1421','MEG1431','MEG1441', ...
    'MEG2411','MEG2421','MEG2431','MEG2441', ...
    'MEG2611','MEG2621','MEG2631','MEG2641'};

opts.timeCourseMontageLabels.frontal = { ...
    'MEG0111','MEG0121','MEG0131','MEG0141', ...
    'MEG0311','MEG0321','MEG0331','MEG0341', ...
    'MEG0511','MEG0521','MEG0531','MEG0541', ...
    'MEG0611','MEG0621','MEG0631','MEG0641', ...
    'MEG0811','MEG0821','MEG0911','MEG0921'};

opts.timeCourseMontageLabels.posterior = { ...
    'MEG1711','MEG1721','MEG1731','MEG1741', ...
    'MEG1811','MEG1821','MEG1831','MEG1841', ...
    'MEG1911','MEG1921','MEG1931','MEG1941', ...
    'MEG2011','MEG2021','MEG2031','MEG2041', ...
    'MEG2111','MEG2121','MEG2131','MEG2141', ...
    'MEG2311','MEG2321','MEG2331','MEG2341'};

% Time-course scaling options
% 'per_channel' is best for inspection because MAG and ECG have different units.
% Options: 'per_channel', 'global', 'manual'
opts.timeCourseScaleMode = 'per_channel';
opts.timeCourseScalePrctile = 98;
opts.timeCourseManualScale = [];     % used only if mode = 'manual'
opts.timeCourseAmpMultiplier = 1.0;
opts.timeCourseOffset = 2.5;

% How many traces to show in the left panel
% For all magnetometers + ECG, this should be about 102 + ECG.
opts.maxTimeCourseChannels = 160;

% Sensor waveform map: show only this interval around spike time
opts.sensorMapWinSec = [-0.150 0.150];

% Sensor waveform map mini-trace scaling
opts.maxSensorWaveforms = 306;
opts.sensorMapTimeScale = 0.12;
opts.sensorMapAmpScale  = 0.045;

% Neuromag layout
opts.layoutFile = fullfile(opts.ftRoot, 'template', 'layout', 'neuromag306all.lay');
if ~isfile(opts.layoutFile)
    opts.layoutFile = 'neuromag306all.lay';
end

% Panel layout positions: [left bottom width height]

% Left time-course panel
opts.axTimePos = [0.085 0.08 0.45 0.82];

% Make GFP shorter/smaller
opts.axGfpPos  = [0.61 0.76 0.34 0.10];

% Make sensor waveform/layout panel bigger
opts.axMapPos  = [0.54 0.05 0.44 0.64];

% Timecourse y-axis sensor labels
opts.timeCourseShowYLabels = true;
opts.timeCourseYLabelEvery = 1;      % label every 5th sensor to avoid crowding
opts.timeCourseLabelFontSize = 6;

% Sensor waveform map display mode
opts.sensorMapDisplayOptions = {'Waveforms', 'Confidence overlay', 'Signed topomap', 'Abs topomap'};
opts.sensorMapDisplayType = 'Waveforms';
opts.confidenceOverlayWinSec = [-0.040 0.080];
opts.confidenceOverlayTopN = 80;
opts.confidenceOverlayBaseColor = [0.25 0.25 0.25];
opts.confidenceOverlayLowColor = [0.00 0.00 0.85];
opts.confidenceOverlayHighColor = [0.95 0.00 0.00];

% Sensor waveform map labels
opts.sensorMapShowLabels = true;
opts.sensorMapLabelEvery = 12;        % use 1 for every sensor, but may be crowded
opts.sensorMapLabelFontSize = 5;

%% ---- Improved display layout settings ----------------------------------

% Use Neuromag/Elekta 306 layout if available
opts.layoutFile = fullfile(opts.ftRoot, 'template', 'layout', 'neuromag306all.lay');

% If the full path does not exist, FieldTrip may still find it by name
if ~isfile(opts.layoutFile)
    opts.layoutFile = 'neuromag306all.lay';
end

% Large left butterfly panel
opts.nButterflyChannels = 80;

% Right-bottom mbrowse-like sensor waveform map
opts.maxSensorWaveforms = 120;
opts.sensorMapTimeScale = 0.08;   % horizontal width of mini waveforms
opts.sensorMapAmpScale  = 0.030;  % vertical height of mini waveforms

%% ---- Reviewed spike waveform template scoring --------------------------

opts.useSpikeWaveTemplate = true;
opts.spikeTemplateFile = '/data/MEG/Research/SpikeDetection/DL_model/Step10_spike_wave_template_reviewed.mat';
opts.spikeTemplateHighCorr = 0.65;
opts.spikeTemplateLowCorr  = 0.35;

if isstruct(optsIn)
    overrideNames = fieldnames(optsIn);
    for iiOverride = 1:numel(overrideNames)
        opts.(overrideNames{iiOverride}) = optsIn.(overrideNames{iiOverride});
    end
    if isfield(optsIn, 'reviewWinSec') && ~isfield(optsIn, 'traceWinSec')
        opts.traceWinSec = optsIn.reviewWinSec;
    end
elseif ~isempty(optsIn)
    warning('Ignoring non-struct reviewer options.');
end

report_review_startup_progress(opts, 0.02, 'Initializing review...');

%% ======================== INITIALIZE ====================================

report_review_startup_progress(opts, 0.05, 'Initializing FieldTrip...');
opts.ftRoot = resolve_fieldtrip_root(opts);
if isdeployed
    fprintf('FieldTrip root: %s\n', opts.ftRoot);
else
    addpath(opts.ftRoot);
    ft_defaults;
    if exist(opts.mneRoot, 'dir')
        addpath(genpath(opts.mneRoot));
    end
    rehash toolboxcache;
end
report_review_startup_progress(opts, 0.14, 'FieldTrip is ready.');

%% ---- Load reviewed spike waveform template -----------------------------

opts.spikeTemplate = [];
opts.tSpikeTemplate = [];

if isfield(opts, 'useSpikeWaveTemplate') && opts.useSpikeWaveTemplate && ...
        isfield(opts, 'spikeTemplateFile') && ~isempty(opts.spikeTemplateFile)
    opts.spikeTemplateFile = resolve_spike_template_file(opts.spikeTemplateFile);
end

if isfield(opts, 'useSpikeWaveTemplate') && opts.useSpikeWaveTemplate && ...
        isfield(opts, 'spikeTemplateFile') && exist(opts.spikeTemplateFile, 'file') == 2
    TT = load(opts.spikeTemplateFile, 'spikeWaveTemplate', 'tTemplate');
    opts.spikeTemplate = TT.spikeWaveTemplate;
    opts.tSpikeTemplate = TT.tTemplate;
    fprintf('Loaded spike waveform template:\n%s\n', opts.spikeTemplateFile);
elseif isfield(opts, 'useSpikeWaveTemplate') && opts.useSpikeWaveTemplate
    warning('Spike waveform template not found. Template scoring skipped: %s', opts.spikeTemplateFile);
end
report_review_startup_progress(opts, 0.18, 'Locating candidate output...');

%% ======================== FIND COMPLETED EVENT FILES =====================

L = dir(fullfile(opts.step6OutDir, opts.filePattern));

if isempty(L)
    error('No Step 6 full MAT files found:\n%s', fullfile(opts.step6OutDir, opts.filePattern));
end

step6Files = fullfile({L.folder}, {L.name})';

fprintf('\nFound %d completed Step 6 files:\n', numel(step6Files));
for i = 1:numel(step6Files)
    fprintf('[%03d] %s\n', i, step6Files{i});
end

sel = 1:numel(step6Files);

%% ======================== REVIEW SELECTED FILES ==========================

nReviewOpened = 0;
nReviewSkipped = 0;
exportResults = cell(numel(step6Files),1);
restoreTraceWindow = ~opts.headlessAutoExport && ...
    ~isfield(optsIn, 'traceWinSec') && ~isfield(optsIn, 'reviewWinSec');
for ff = sel(:)'

    fprintf('\n============================================================\n');
    fprintf('Reviewing file %d/%d:\n%s\n', ff, numel(step6Files), step6Files{ff});
    fprintf('============================================================\n');

    [didOpen, exportResults{ff}] = review_one_step6_file(step6Files{ff}, opts, restoreTraceWindow);
    nReviewOpened = nReviewOpened + double(didOpen);
    nReviewSkipped = nReviewSkipped + double(~didOpen);
end

if opts.headlessAutoExport
    fprintf('\nAuto-spike export finished: %d file(s) processed.\n', numel(step6Files));
else
    fprintf('\nReview session finished: %d opened, %d skipped because no candidates were available.\n', ...
        nReviewOpened, nReviewSkipped);
end

end

%% ========================================================================
% Main review function
% ========================================================================

function [reviewOpened, exportResult] = review_one_step6_file(step6MatFile, opts, restoreTraceWindow)

reviewOpened = false;
exportResult = [];

[step6Dir, step6Base, ~] = fileparts(step6MatFile);

outMat  = fullfile(step6Dir, [step6Base '_interactive_reviewed.mat']);
outCsv  = fullfile(step6Dir, [step6Base '_interactive_reviewed.csv']);
outXlsx = fullfile(step6Dir, [step6Base '_interactive_reviewed.xlsx']);

%% ---- Load Step 6 output ----

report_review_startup_progress(opts, 0.22, 'Loading candidate output...');
S = load(step6MatFile);
report_review_startup_progress(opts, 0.34, 'Candidate output loaded.');

if opts.headlessAutoExport && isfield(S, 'Treviewed')
    S.Tfull = S.Treviewed;
elseif opts.headlessAutoExport && isfield(S, 'Tfeedback')
    S.Tfull = S.Tfeedback;
elseif opts.headlessAutoExport && isfield(S, 'TfullFeedback')
    S.Tfull = S.TfullFeedback;
end
if ~isfield(S, 'Tfull')
    error('Step 6 MAT file does not contain Tfull: %s', step6MatFile);
end

if ~isfield(S, 'opts')
    error('Step 6 MAT file does not contain opts: %s', step6MatFile);
end

Tfull = S.Tfull;
opts6 = S.opts;
scanScores = [];
if isfield(S, 'scanScores') && valid_scan_score_trace(S.scanScores)
    scanScores = S.scanScores;
end
if opts.headlessAutoExport && isfield(S, 'opts6')
    opts6 = S.opts6; % S.opts in reviewed/feedback MATs is NOT detector opts.
end
modelFile = '';
if isfield(S, 'modelFile')
    modelFile = char(string(S.modelFile));
end
if isempty(modelFile) && isfield(opts6, 'modelFile')
    modelFile = char(string(opts6.modelFile));
end
if isempty(modelFile) && height(Tfull) > 0 && ismember('modelFile', Tfull.Properties.VariableNames)
    savedModel = string(Tfull.modelFile);
    modelFile = char(savedModel(1));
end

if height(Tfull) == 0
    fprintf('No candidates passed the detector threshold; review skipped:\n%s\n', step6MatFile);
    report_review_startup_progress(opts, 1.00, ...
        'No candidates passed the detector threshold; review skipped.');
    return;
end

if height(Tfull) > 0 && ismember('rawFile', Tfull.Properties.VariableNames)
    rawPaths = string(Tfull.rawFile);
    rawFile = char(rawPaths(1));
elseif isfield(S, 'rawFile')
    rawFile = char(string(S.rawFile));
elseif isfield(opts6, 'rawFile')
    rawFile = char(string(opts6.rawFile));
else
    rawFile = '';
end

% rawFile = opts6.rawFile;

if ~isfile(rawFile)
    error('Raw FIF file not found:\n%s', rawFile);
end

% Resume previous labels if available
if opts.resumeExistingReview && isfile(outMat)
    R = load(outMat, 'Treviewed');
    if isfield(R, 'Treviewed') && height(R.Treviewed) == height(Tfull)
        fprintf('Resuming existing review:\n%s\n', outMat);
        Tfull = R.Treviewed;
        if restoreTraceWindow && ~isempty(whos('-file', outMat, 'opts'))
            saved = load(outMat, 'opts');
            if isstruct(saved.opts) && isscalar(saved.opts)
                if isfield(saved.opts, 'traceWinSec') && ...
                        isempty(trace_window_validation(saved.opts.traceWinSec))
                    opts.traceWinSec = saved.opts.traceWinSec;
                elseif isfield(saved.opts, 'reviewWinSec') && ...
                        isempty(trace_window_validation(saved.opts.reviewWinSec)) && ...
                        ~isequal(double(saved.opts.reviewWinSec(:).'), [-0.750 0.750])
                    opts.traceWinSec = saved.opts.reviewWinSec;
                end
            end
        end
    end
end

% Ensure review columns exist
if ~ismember('reviewLabel', Tfull.Properties.VariableNames)
    Tfull.reviewLabel = nan(height(Tfull),1);
end

if ~ismember('reviewType', Tfull.Properties.VariableNames)
    Tfull.reviewType = repmat({''}, height(Tfull), 1);
end

if ~ismember('reviewNotes', Tfull.Properties.VariableNames)
    Tfull.reviewNotes = repmat({''}, height(Tfull), 1);
end

%% ---- Load MEG ----

fprintf('\nLoading raw MEG:\n%s\n', rawFile);

report_review_startup_progress(opts, 0.38, 'Loading and filtering raw MEG...');
[dataMat, chanLabels, Fs] = load_meg_for_review(rawFile, opts, opts6);
if ~opts.headlessAutoExport
    opts.eegChannelMap = load_review_eeg_map(opts.eegChannelMap, step6Dir);
end
report_review_startup_progress(opts, 0.66, 'Raw MEG loaded.');

% Identify channel groups for display
chInfo = get_channel_groups(chanLabels);

if numel(chInfo.megIdx) < 306
    warning('Fewer than 306 MEG channels found: %d', numel(chInfo.megIdx));
end

% Model/GFP/sensor map should use MEG channels only
nMegUse = min(306, numel(chInfo.megIdx));
megModelIdx = chInfo.megIdx(1:nMegUse);

% If model normalization has Cmodel channels, use exactly that many MEG channels
if exist('Cmodel','var') && numel(megModelIdx) >= Cmodel
    megModelIdx = megModelIdx(1:Cmodel);
end

fprintf('Loaded MEG: %d channels x %d samples, Fs=%.3f Hz\n', ...
    size(dataMat,1), size(dataMat,2), Fs);

% The loaded data Fs is the review/indexing clock. Local candidate sample
% columns may have been saved in the Step 6/model clock, so preserve that
% source Fs separately and convert into the loaded data clock below.
FsReview = double(Fs);
FsEventLocal = FsReview;
if isfield(S, 'FsData') && ~isempty(S.FsData)
    FsEventLocal = double(S.FsData);
elseif isfield(S, 'FsModel') && ~isempty(S.FsModel)
    FsEventLocal = double(S.FsModel);
end

if isfield(S, 'FsModel') && abs(double(S.FsModel) - FsReview) > 1e-6
    fprintf('Loaded Fs %.3f differs from saved/model Fs %.3f; mapping candidate samples into loaded Fs.\n', ...
        FsReview, double(S.FsModel));
end

% Load normalization if possible; otherwise display robust normalized data
[mu, sig] = get_display_mu_sig(S, opts6, size(dataMat,1));

%% ---- Candidate sample mapping ----

hdr = ft_read_header(rawFile);

if isfield(hdr, 'orig') && isfield(hdr.orig, 'sfreq')
    fs_hdr = hdr.orig.sfreq;
else
    fs_hdr = hdr.Fs;
end

try
    first_samp = double(hdr.orig.raw.first_samp);
catch
    first_samp = 0;
end

if opts.headlessAutoExport && isfield(S, 'FsReview') && ...
        isfield(S, 'eventSampleLocal') && numel(S.eventSampleLocal) == height(Tfull)
    % Feedback/review tables retain detector-clock refinedSampleLocal, but
    % their saved eventSampleLocal is already mapped into the review clock.
    assert(isscalar(S.FsReview) && isfinite(S.FsReview) && S.FsReview > 0, ...
        'Invalid saved review sampling rate.');
    eventSampleLocal = round((double(S.eventSampleLocal(:))-1) ./ double(S.FsReview) .* FsReview) + 1;
else
    eventSampleLocal = get_candidate_local_samples(Tfull, FsReview, fs_hdr, first_samp, FsEventLocal);
end
if opts.headlessAutoExport && isfield(S, 'FsReview') && abs(double(S.FsReview)-FsReview) > 1e-6
    % Cached GFP/onset samples use the saved review clock too.
    for timingCol = {'gfpPeakSampleLocal','spikeOnsetSampleLocal'}
        if ismember(timingCol{1}, Tfull.Properties.VariableNames)
            Tfull.(timingCol{1}) = round((double(Tfull.(timingCol{1}))-1) ./ double(S.FsReview) .* FsReview) + 1;
        end
    end
end

eventTimePreviewSec = (double(eventSampleLocal(:)) - 1) ./ FsReview;
eventTimePreviewSec = eventTimePreviewSec(isfinite(eventTimePreviewSec));
if ~isempty(eventTimePreviewSec)
    fprintf('Candidate mne-browse/raw-start time range for review/export: %.3f to %.3f s (candidate Fs %.3f -> review Fs %.3f)\n', ...
        min(eventTimePreviewSec), max(eventTimePreviewSec), FsEventLocal, FsReview);
end

valid = eventSampleLocal > 1 & eventSampleLocal < size(dataMat,2);
if any(~valid)
    fprintf('Dropping %d events outside recording boundaries.\n', sum(~valid));
    Tfull = Tfull(valid,:);
    eventSampleLocal = eventSampleLocal(valid);
end

if isempty(eventSampleLocal)
    fprintf('No valid candidates remain after the recording-boundary check; review skipped.\n');
    report_review_startup_progress(opts, 1.00, ...
        'No valid candidates remain after the boundary check; review skipped.');
    return;
end

% GFP-peak and onset metadata are cached and completed for the table below.
eventSampleLocalGfpPeak = eventSampleLocal;
if ~ismember('gfpPeakSampleLocal', Tfull.Properties.VariableNames)
    Tfull.gfpPeakSampleLocal = nan(height(Tfull),1);
else
    cachedGfp = double(Tfull.gfpPeakSampleLocal(:));
    goodCachedGfp = isfinite(cachedGfp) & cachedGfp > 1;
    eventSampleLocalGfpPeak(goodCachedGfp) = round(cachedGfp(goodCachedGfp));
end
if ~ismember('gfpPeakTimeSec', Tfull.Properties.VariableNames)
    Tfull.gfpPeakTimeSec = nan(height(Tfull),1);
end
if ~ismember('gfpSnapOffsetMs', Tfull.Properties.VariableNames)
    Tfull.gfpSnapOffsetMs = nan(height(Tfull),1);
end
if ~ismember('gfpSnapUsed', Tfull.Properties.VariableNames)
    Tfull.gfpSnapUsed = false(height(Tfull),1);
end

eventSampleLocalSpikeOnset = nan(height(Tfull),1);
if ~ismember('spikeOnsetSampleLocal', Tfull.Properties.VariableNames)
    Tfull.spikeOnsetSampleLocal = nan(height(Tfull),1);
else
    cachedOnset = double(Tfull.spikeOnsetSampleLocal(:));
    goodCachedOnset = isfinite(cachedOnset) & cachedOnset > 1;
    eventSampleLocalSpikeOnset(goodCachedOnset) = round(cachedOnset(goodCachedOnset));
end
if ~ismember('spikeOnsetTimeSec', Tfull.Properties.VariableNames)
    Tfull.spikeOnsetTimeSec = nan(height(Tfull),1);
end
if ~ismember('onsetToGfpPeakMs', Tfull.Properties.VariableNames)
    Tfull.onsetToGfpPeakMs = nan(height(Tfull),1);
end
if ~ismember('onsetConfidence', Tfull.Properties.VariableNames)
    Tfull.onsetConfidence = nan(height(Tfull),1);
end
if ~ismember('onsetSnr', Tfull.Properties.VariableNames)
    Tfull.onsetSnr = nan(height(Tfull),1);
end
if ~ismember('onsetValid', Tfull.Properties.VariableNames)
    Tfull.onsetValid = false(height(Tfull),1);
end
if ~ismember('onsetMethod', Tfull.Properties.VariableNames)
    Tfull.onsetMethod = repmat({''}, height(Tfull), 1);
elseif ~iscell(Tfull.onsetMethod)
    Tfull.onsetMethod = cellstr(string(Tfull.onsetMethod));
end
if ~ismember('spikeOnsetSource', Tfull.Properties.VariableNames)
    Tfull.spikeOnsetSource = repmat({''}, height(Tfull), 1);
elseif ~iscell(Tfull.spikeOnsetSource)
    Tfull.spikeOnsetSource = cellstr(string(Tfull.spikeOnsetSource));
end
[~, modelEventTimeSec0, ~] = local_sample_to_eve_clock(eventSampleLocal, FsReview, fs_hdr, first_samp);
Tfull.modelEventSampleLocal = double(eventSampleLocal(:));
Tfull.modelEventTimeSec = modelEventTimeSec0(:);
if ~ismember('gfpPeakSource', Tfull.Properties.VariableNames)
    Tfull.gfpPeakSource = repmat({''}, height(Tfull), 1);
elseif ~iscell(Tfull.gfpPeakSource)
    Tfull.gfpPeakSource = cellstr(string(Tfull.gfpPeakSource));
end
if numel(Tfull.gfpPeakSource) < height(Tfull)
    Tfull.gfpPeakSource(end+1:height(Tfull),1) = {''};
elseif numel(Tfull.gfpPeakSource) > height(Tfull)
    Tfull.gfpPeakSource = Tfull.gfpPeakSource(1:height(Tfull));
end
Tfull.gfpDuplicateKeep = true(height(Tfull),1);
Tfull.gfpDuplicateGroup = nan(height(Tfull),1);
Tfull.gfpDuplicateOf = nan(height(Tfull),1);
Tfull.gfpDuplicateN = ones(height(Tfull),1);
Tfull.gfpDuplicateWindowMs = zeros(height(Tfull),1);
Tfull.exportEventSampleLocal = double(eventSampleLocal(:));
Tfull.exportEventTimeSec = modelEventTimeSec0(:);
Tfull.exportTimeSource = repmat({'model_candidate'}, height(Tfull), 1);


%% ---- Prepare sensor layout ----

report_review_startup_progress(opts, 0.69, 'Preparing sensor layout...');
dataLite = [];
dataLite.label = chanLabels(megModelIdx);
dataLite.fsample = FsReview;
dataLite.trial = {dataMat(megModelIdx,1:min(size(dataMat,2), round(FsReview)))};
dataLite.time = {(0:size(dataLite.trial{1},2)-1)/FsReview};

layout = get_sensor_layout(dataLite, chanLabels(megModelIdx), opts);
report_review_startup_progress(opts, 0.74, 'Preparing review-support scores...');

if ~isfield(opts, 'computeReviewSupportScores') || opts.computeReviewSupportScores
    if has_cached_review_support_scores(Tfull) && ~opts.autoExportRefreshScores
        fprintf('Using cached review-support scores from the resumed review file.\n');
        report_review_startup_progress(opts, 0.88, 'Using cached review-support scores.');
    else
        Tfull = add_review_support_scores( ...
            Tfull, eventSampleLocal, dataMat, chanLabels, FsReview, ...
            megModelIdx, layout, mu, sig, opts, opts.spikeTemplate, opts.tSpikeTemplate);
    end
end
report_review_startup_progress(opts, 0.90, 'Review-support scores ready.');

%% ---- Choose initial event ----

i0 = [];
if ~isfield(opts, 'startAtFirstCandidate') || ~opts.startAtFirstCandidate
    i0 = find(isnan(Tfull.reviewLabel), 1, 'first');
end

if isempty(i0) && (~isfield(opts, 'startAtFirstCandidate') || ~opts.startAtFirstCandidate)
    i0 = 1;
    fprintf('All events already have labels. Starting at event 1.\n');
elseif isempty(i0)
    i0 = 1;
    fprintf('Starting at first candidate: %d/%d\n', i0, height(Tfull));
else
    fprintf('Starting at first unlabeled event: %d/%d\n', i0, height(Tfull));
end

state.i = i0;
if ~isfield(opts, 'navigatorAutoFbFilterOptions') || isempty(opts.navigatorAutoFbFilterOptions)
    opts.navigatorAutoFbFilterOptions = {'All', 'auto-spike', 'auto-spike outliers', 'review', 'hard-FP', 'auto-no-spike', 'human-spike', 'human-no-spike'};
end
if ~isfield(opts, 'navigatorAutoFbFilter') || isempty(opts.navigatorAutoFbFilter)
    opts.navigatorAutoFbFilter = opts.navigatorAutoFbFilterOptions{1};
end
state.navigatorAutoFbFilter = opts.navigatorAutoFbFilter;
regionOptions = {'All regions','Left','Right','Anterior','Posterior','Unknown'};
if ~isfield(opts, 'navigatorRegionFilter') || isempty(opts.navigatorRegionFilter)
    opts.navigatorRegionFilter = regionOptions{1};
end
regionValue = find(strcmpi(regionOptions, strtrim(char(string(opts.navigatorRegionFilter)))), 1);
if isempty(regionValue), regionValue = 1; end
opts.navigatorRegionFilter = regionOptions{regionValue};
if ~isfield(opts, 'navigatorGlossaryFile') || isempty(opts.navigatorGlossaryFile)
    opts.navigatorGlossaryFile = fullfile(opts.step6OutDir, ...
        'Interactive_Review_Terminology.csv');
end
if ~isfield(opts, 'navigatorVisibleColumns') || isempty(opts.navigatorVisibleColumns)
    opts.navigatorVisibleColumns = { ...
        'Event','Time','Model p','Spike','Artifact','Classic','Transient', ...
        'Template','Region','Focal','Extent %','Nact','Auto label','Dup','Review'};
end
if ~isfield(opts, 'navigatorVisibleColumnsFile') || isempty(opts.navigatorVisibleColumnsFile)
    opts.navigatorVisibleColumnsFile = fullfile(opts.step6OutDir, ...
        'Interactive_Review_Visible_Columns.mat');
end
if exist(opts.navigatorVisibleColumnsFile, 'file') == 2
    try
        savedColumnPrefs = load(opts.navigatorVisibleColumnsFile, 'visibleColumns');
        if isfield(savedColumnPrefs, 'visibleColumns') && ~isempty(savedColumnPrefs.visibleColumns)
            opts.navigatorVisibleColumns = cellstr(string(savedColumnPrefs.visibleColumns));
        end
    catch ME
        warning('Could not load saved table-column preferences: %s', ME.message);
    end
end

if ~isfield(opts, 'timeCourseMontages') || isempty(opts.timeCourseMontages)
    opts.timeCourseMontages = {opts.timeCourseSensorType};
end
if strcmpi(opts.timeCourseSensorType, 'EEGMCW montage NegativeUp') && ...
        any(strcmpi(opts.timeCourseMontages, 'EEG MCW montage NegativeUp'))
    opts.timeCourseSensorType = 'EEG MCW montage NegativeUp';
end

state.montageIndex = find(strcmpi(opts.timeCourseMontages, opts.timeCourseSensorType), 1, 'first');
if isempty(state.montageIndex)
    state.montageIndex = 1;
    opts.timeCourseSensorType = opts.timeCourseMontages{state.montageIndex};
end

if ~isfield(opts, 'timeAxisDisplayOptions') || isempty(opts.timeAxisDisplayOptions)
    opts.timeAxisDisplayOptions = {'MEG time', 'Relative'};
end
if ~isfield(opts, 'timeAxisDisplayType') || isempty(opts.timeAxisDisplayType)
    opts.timeAxisDisplayType = opts.timeAxisDisplayOptions{1};
end
state.timeAxisIndex = find(strcmpi(opts.timeAxisDisplayOptions, opts.timeAxisDisplayType), 1, 'first');
if isempty(state.timeAxisIndex)
    state.timeAxisIndex = 1;
    opts.timeAxisDisplayType = opts.timeAxisDisplayOptions{state.timeAxisIndex};
end

if ~isfield(opts, 'snapToGfpPeakDefault') || isempty(opts.snapToGfpPeakDefault)
    opts.snapToGfpPeakDefault = false;
end
if ~isfield(opts, 'eventTimingModeOptions') || isempty(opts.eventTimingModeOptions)
    opts.eventTimingModeOptions = {'Candidate time','GFP peak','Spike onset'};
end
if ~isfield(opts, 'eventTimingModeDefault') || isempty(opts.eventTimingModeDefault)
    if logical(opts.snapToGfpPeakDefault)
        opts.eventTimingModeDefault = 'gfp_peak';
    else
        opts.eventTimingModeDefault = 'candidate';
    end
end
state.eventTimingMode = normalize_event_timing_mode(opts.eventTimingModeDefault);
switch state.eventTimingMode
    case 'spike_onset'
        state.eventTimingIndex = 3;
    case 'gfp_peak'
        state.eventTimingIndex = 2;
    otherwise
        state.eventTimingIndex = 1;
end
state.snapToGfpPeak = ~strcmp(state.eventTimingMode, 'candidate');
if ~isfield(opts, 'mergeDuplicateTimepointsDefault') || isempty(opts.mergeDuplicateTimepointsDefault)
    opts.mergeDuplicateTimepointsDefault = true;
end
if ~isfield(opts, 'showMergedDuplicatesDefault') || isempty(opts.showMergedDuplicatesDefault)
    opts.showMergedDuplicatesDefault = false;
end
if ~isfield(opts, 'snapDedupWindowMs') || isempty(opts.snapDedupWindowMs)
    opts.snapDedupWindowMs = 100;
end
if ~isfield(opts, 'autoSpikeUseProb') || isempty(opts.autoSpikeUseProb)
    opts.autoSpikeUseProb = true;
end
if ~isfield(opts, 'autoSpikeProbMin') || isempty(opts.autoSpikeProbMin)
    opts.autoSpikeProbMin = 0.80;
end
if ~isfield(opts, 'autoSpikeScoreMin') || isempty(opts.autoSpikeScoreMin)
    opts.autoSpikeScoreMin = 0.70;
end
if ~isfield(opts, 'autoSpikeUseScore') || isempty(opts.autoSpikeUseScore)
    opts.autoSpikeUseScore = false;
end
if ~isfield(opts, 'autoSpikeArtifactMax') || isempty(opts.autoSpikeArtifactMax)
    opts.autoSpikeArtifactMax = 0.30;
end
if ~isfield(opts, 'autoSpikeUseArtifact') || isempty(opts.autoSpikeUseArtifact)
    opts.autoSpikeUseArtifact = false;
end
if ~isfield(opts, 'autoSpikeUseTemplate') || isempty(opts.autoSpikeUseTemplate)
    opts.autoSpikeUseTemplate = false;
end
if ~isfield(opts, 'autoSpikeTemplateMin') || isempty(opts.autoSpikeTemplateMin)
    opts.autoSpikeTemplateMin = 0.60;
end
if ~isfield(opts, 'autoSpikeUseFocality') || isempty(opts.autoSpikeUseFocality)
    opts.autoSpikeUseFocality = false;
end
if ~isfield(opts, 'autoSpikeFocalityMin') || isempty(opts.autoSpikeFocalityMin)
    opts.autoSpikeFocalityMin = 0.40;
end
if ~isfield(opts, 'autoSpikeUseAid') || isempty(opts.autoSpikeUseAid)
    opts.autoSpikeUseAid = false;
end
if ~isfield(opts, 'autoSpikeAidMin') || isempty(opts.autoSpikeAidMin)
    opts.autoSpikeAidMin = 0.70;
end
if ~isfield(opts, 'autoSpikeUseClassic') || isempty(opts.autoSpikeUseClassic)
    opts.autoSpikeUseClassic = false;
end
if ~isfield(opts, 'autoSpikeClassicMin') || isempty(opts.autoSpikeClassicMin)
    opts.autoSpikeClassicMin = 0.60;
end
if ~isfield(opts, 'autoSpikeUseTransient') || isempty(opts.autoSpikeUseTransient)
    opts.autoSpikeUseTransient = false;
end
if ~isfield(opts, 'autoSpikeTransientMin') || isempty(opts.autoSpikeTransientMin)
    opts.autoSpikeTransientMin = 0.60;
end
if ~isfield(opts, 'autoSpikeUseExtent') || isempty(opts.autoSpikeUseExtent)
    opts.autoSpikeUseExtent = false;
end
if ~isfield(opts, 'autoSpikeExtentMax') || isempty(opts.autoSpikeExtentMax)
    opts.autoSpikeExtentMax = 0.35;
end
state.mergeDuplicateTimepoints = logical(opts.mergeDuplicateTimepointsDefault);
if state.mergeDuplicateTimepoints && strcmp(state.eventTimingMode, 'candidate')
    state.eventTimingMode = 'gfp_peak';
    state.eventTimingIndex = 2;
    state.snapToGfpPeak = true;
end
state.showMergedDuplicates = logical(opts.showMergedDuplicatesDefault);
state.duplicateStateDirty = true;
state.duplicateScopeRows = [];
state.navigatorMergeScopeIdx = [];
state.exportBusy = false;
state.uiProgressActive = false;
state.tableTimingReady = false;
state.tableTimingSettings = struct();
state.tableTimingMode = '';
state.tableTimingBusy = false;

if ~isfield(opts, 'gfpDisplayOptions') || isempty(opts.gfpDisplayOptions)
    opts.gfpDisplayOptions = {'Global'};
end

if ~isfield(opts, 'gfpDisplayType') || isempty(opts.gfpDisplayType)
    opts.gfpDisplayType = opts.gfpDisplayOptions{1};
end

if ~isfield(opts, 'sensorMapDisplayOptions') || isempty(opts.sensorMapDisplayOptions)
    opts.sensorMapDisplayOptions = {'Waveforms', 'Confidence overlay', 'Signed topomap', 'Abs topomap'};
end
if ~isfield(opts, 'sensorMapDisplayType') || isempty(opts.sensorMapDisplayType)
    opts.sensorMapDisplayType = opts.sensorMapDisplayOptions{1};
end
if ~isfield(opts, 'confidenceOverlayWinSec') || isempty(opts.confidenceOverlayWinSec)
    opts.confidenceOverlayWinSec = [-0.040 0.080];
end
if ~isfield(opts, 'confidenceOverlayTopN') || isempty(opts.confidenceOverlayTopN)
    opts.confidenceOverlayTopN = 80;
end
if ~isfield(opts, 'confidenceOverlayBaseColor') || isempty(opts.confidenceOverlayBaseColor)
    opts.confidenceOverlayBaseColor = [0.25 0.25 0.25];
end
if ~isfield(opts, 'confidenceOverlayLowColor') || isempty(opts.confidenceOverlayLowColor)
    opts.confidenceOverlayLowColor = [0.00 0.00 0.85];
end
if ~isfield(opts, 'confidenceOverlayHighColor') || isempty(opts.confidenceOverlayHighColor)
    opts.confidenceOverlayHighColor = [0.95 0.00 0.00];
end
state.mapDisplayIndex = find(strcmpi(opts.sensorMapDisplayOptions, opts.sensorMapDisplayType), 1, 'first');
if isempty(state.mapDisplayIndex)
    state.mapDisplayIndex = 1;
    opts.sensorMapDisplayType = opts.sensorMapDisplayOptions{state.mapDisplayIndex};
end

state.gfpIndex = find(strcmpi(opts.gfpDisplayOptions, opts.gfpDisplayType), 1, 'first');
if isempty(state.gfpIndex)
    state.gfpIndex = 1;
    opts.gfpDisplayType = opts.gfpDisplayOptions{state.gfpIndex};
end

autoLabelsUpdated = recompute_auto_feedback_labels(false);
initialRegionRows = apply_region_filter((1:height(Tfull))');
if ~isempty(initialRegionRows) && ~ismember(state.i, initialRegionRows)
    state.i = initialRegionRows(1);
end

if opts.headlessAutoExport
    if ~autoLabelsUpdated
        error('SpikeScout:MissingAutoSpikeScores', ...
            'Required scores are missing. Enable score refresh and supply a template if template filtering is enabled.');
    end
    report_review_startup_progress(opts, 0.91, 'Finding auto-spike events with reviewer filters...');
    idxAuto = find(strcmpi(strtrim(string(Tfull.pseudoLabel)), 'auto-spike'));
    idxAuto = apply_region_filter(idxAuto);
    nPass = numel(idxAuto);
    if state.mergeDuplicateTimepoints
        [autoKeep, ~, ~, ~] = compute_duplicate_state_for_rows(idxAuto);
        idxAuto = idxAuto(autoKeep(idxAuto));
    end
    if isempty(idxAuto)
        error('SpikeScout:NoAutoSpikes', 'No auto-spike rows passed the selected reviewer filters.');
    end
    report_review_startup_progress(opts, 0.96, 'Resolving GFP/onset export times...');
    eventAuto = get_export_event_samples(idxAuto);
    [eventAuto, timeOrder] = sort(eventAuto);
    idxAuto = idxAuto(timeOrder);
    Tauto = Tfull(idxAuto,:);
    Tauto.reviewLabel(:) = NaN; % Automatic set, all use the chosen spike code.
    exportBase = opts.autoExportBaseMat;
    if isempty(exportBase), exportBase = fullfile(step6Dir, [step6Base '.mat']); end
    report_review_startup_progress(opts, 0.99, 'Writing auto-spike EVE with reviewer clock...');
    eveFile = export_listed_eve_file(Tauto, eventAuto, rawFile, FsReview, ...
        opts.reviewedSpikeCode, opts.reviewedNoSpikeCode, opts.reviewedSpikeCode, ...
        exportBase, region_export_label(opts.autoExportListLabel));
    [sampleAbs, timeRel, timeFile] = local_sample_to_eve_clock(eventAuto, FsReview, fs_hdr, first_samp);
    exportResult = struct('eveFile',eveFile, 'nEvents',height(Tfull), ...
        'nPass',nPass, 'nExport',numel(idxAuto), 'nMergedOut',nPass-numel(idxAuto), ...
        'rawFile',rawFile, 'sourceMat',step6MatFile, 'FsReview',FsReview, ...
        'eventTimingMode',state.eventTimingMode, 'mergeWindowMs',opts.snapDedupWindowMs, ...
        'regionFilter',opts.navigatorRegionFilter, ...
        'rowIndices',idxAuto, 'eventSampleLocal',eventAuto, 'eventSampleAbs',sampleAbs, ...
        'eventTimeSec',timeRel, 'eventTimeFileSec',timeFile, ...
        'exportTimeSource',{get_export_time_sources(idxAuto)});
    report_review_startup_progress(opts, 1, sprintf('Exported %d auto-spike event(s).', numel(idxAuto)));
    return; % Never open figures or write/overwrite review/feedback MATs.
end

%% ---- Create interactive figure ----
% %% ---- Create single-window GUI ------------------------------------------

reviewTitleBase = char(step6Base);
if numel(reviewTitleBase) > 72
    reviewTitleBase = [reviewTitleBase(1:69) '...'];
end

report_review_startup_progress(opts, 0.92, 'Creating review windows...');
fig = figure('Name', sprintf('Review: %s', reviewTitleBase), ...
    'NumberTitle','off', ...
    'Tag','SpikeScoutReviewMain', ...
    'MenuBar','none', ...
    'ToolBar','none', ...
    'Resize','on', ... % Normalized controls scale with the review window.
    'Color',[0.975 0.975 0.975], ...
    'Units','normalized', ...
    'Position', opts.mainFigPosition, ...
    'WindowKeyPressFcn',@onKey, ...
    'CloseRequestFcn',@(src,event)saveAndQuit());

plotFig = [];
navFig = [];

if isfield(opts, 'useSeparateNavigatorFigure') && opts.useSeparateNavigatorFigure

    navFig = figure('Name', sprintf('Candidate navigator: %s', step6Base), ...
        'NumberTitle','off', ...
        'Tag','SpikeScoutReviewNavigator', ...
        'MenuBar','none', ...
        'ToolBar','none', ...
        'Color',[0.965 0.965 0.965], ...
        'Units','normalized', ...
        'Position', opts.navigatorFigPosition, ...
        'WindowKeyPressFcn',@onKey, ...
        'CloseRequestFcn',@closeNavigatorWindow);

    controlPanel = uipanel('Parent', fig, ...
        'Units','normalized', ...
        'Position', opts.compactControlPanelPos, ...
        'BackgroundColor',[0.975 0.975 0.975], ...
        'BorderType','none');

    probPanel = uipanel('Parent', fig, ...
        'Units','normalized', ...
        'Position', opts.separateProbPanelPos, ...
        'BackgroundColor','w', ...
        'BorderType','etchedin');

    if isfield(opts, 'useSeparateReviewPlotFigure') && ...
            opts.useSeparateReviewPlotFigure
        plotFig = figure('Name', sprintf('Review plots: %s', step6Base), ...
            'NumberTitle','off', ...
            'Tag','SpikeScoutReviewPlots', ...
            'MenuBar','none', ...
            'ToolBar','figure', ...
            'Color','w', ...
            'Units','normalized', ...
            'Position', opts.reviewPlotFigPosition, ...
            'WindowKeyPressFcn',@onKey, ...
            'CloseRequestFcn',@closeReviewPlotWindow);
        plotPanel = uipanel('Parent', plotFig, ...
            'Units','normalized', ...
            'Position', opts.standalonePlotPanelPos, ...
            'BackgroundColor','w', ...
            'BorderType','none');
    else
        plotPanel = uipanel('Parent', fig, ...
            'Units','normalized', ...
            'Position', opts.separatePlotPanelPos, ...
            'BackgroundColor','w', ...
            'BorderType','none');
    end

    navigatorPanel = uipanel('Parent', navFig, ...
        'Units','normalized', ...
        'Position', opts.separateNavigatorPanelPos, ...
        'BorderType','none', ...
        'BackgroundColor',[0.965 0.965 0.965]);

    opts.navigatorTablePosition = opts.separateNavigatorTablePosition;

else

    controlPanel = uipanel('Parent', fig, ...
        'Units','normalized', ...
        'Position', opts.controlPanelPos, ...
        'BackgroundColor',[0.94 0.94 0.94], ...
        'BorderType','etchedin');

    probPanel = uipanel('Parent', fig, ...
        'Units','normalized', ...
        'Position', opts.probPanelPos, ...
        'BackgroundColor','w', ...
        'BorderType','etchedin');

    plotPanel = uipanel('Parent', fig, ...
        'Units','normalized', ...
        'Position', opts.plotPanelPos, ...
        'BackgroundColor','w', ...
        'BorderType','none');

    navigatorPanel = uipanel('Parent', fig, ...
        'Units','normalized', ...
        'Position', opts.navigatorPanelPos, ...
        'BorderType','none', ...
        'BackgroundColor',[0.965 0.965 0.965]);
end

% Full-width probability strip
axProb = axes('Parent', probPanel, ...
    'Units','normalized', ...
    'Position', [0.035 0.14 0.94 0.78]);

% Transient plot state. Inspection never modifies the candidate table.
inspection = struct('center', [], 'viewCenterSec', [], 'mapSample', [], 'row', [], ...
    'dragStart', [], 'interval', [], 'scores', [], 'shade', [], 'mapMarker', [], ...
    'intervalEdges', [], 'busy', false);
axTime = [];
axGfp = [];
axMap = [];
timeSlider = [];
jumpTimeEdit = [];
selectWindowButton = [];
checkModelButton = [];
candidateViewButton = [];
inspectionStatus = [];
traceBandHz = [];
traceBandChoice = 1;
traceBandOptions = {'Trace BP: Off', '1-70 Hz', '5-50 Hz', 'Custom...'};
createReviewPlotAxes();

navTable = [];
autoFbDropdown = [];
regionDropdown = [];
montageDropdown = [];
gfpDropdown = [];
mapDropdown = [];
mapWinStartEdit = [];
mapWinEndEdit = [];
timeAxisDropdown = [];
eventTimingDropdown = [];
mergeDuplicateCheckbox = [];
autoSpikeProbUseChk = [];
autoSpikeProbEdit = [];
autoSpikeScoreUseChk = [];
autoSpikeScoreEdit = [];
autoSpikeArtifactUseChk = [];
autoSpikeArtifactEdit = [];
autoSpikeTemplateUseChk = [];
autoSpikeTemplateEdit = [];
autoSpikeFocalityUseChk = [];
autoSpikeFocalityEdit = [];
autoSpikeAidUseChk = [];
autoSpikeAidEdit = [];
autoSpikeClassicUseChk = [];
autoSpikeClassicEdit = [];
autoSpikeTransientUseChk = [];
autoSpikeTransientEdit = [];
autoSpikeExtentUseChk = [];
autoSpikeExtentEdit = [];
autoSpikeDefaultsBtn = [];
autoSpikePermissiveBtn = [];
exportTableEveBtn = [];
exportAllAutoEveBtn = [];
exportReviewedEveBtn = [];
navProgressText = [];
navProgressTrack = [];
navProgressFill = [];
winStartEdit = [];
winEndEdit = [];
ampScaleEdit = [];
traceGapEdit = [];
probFig = [];
probFigAx = [];
probFigCursor = [];
probFigScoreButton = [];
probFigScoring = false;
listedMarkersCheckbox = [];
autoSpikeMarkersCheckbox = [];
probAx = axProb;
if ~isfield(opts, 'showProbabilityNavigator') || ~opts.showProbabilityNavigator
    set(probPanel, 'Visible', 'off');
    set(axProb, 'Visible', 'off');
    probAx = [];
end

% The probability strip is optional. When hidden, probAx is empty and
% updateProbabilityNavigator returns without drawing the bar.

add_buttons();
createReviewNavigator();
installShortcutKeyHandlers();
report_review_startup_progress(opts, 0.98, 'Drawing the first candidate...');

figure(fig);
drawnow;
updateReviewNavigator();
plotCurrent();
drawnow;
report_review_startup_progress(opts, 1.00, 'Review ready.');
reviewOpened = true;
if isfield(opts, 'autoOpenProbabilityPlot') && opts.autoOpenProbabilityPlot
    openProbabilityPlot();
end

uiwait(fig);

%% ===================== Nested callbacks ==============================

    function add_buttons()

        delete(findall(controlPanel, 'Type', 'uicontrol'));

        bg = [0.975 0.975 0.975];
        labelColor = [0.18 0.18 0.18];

        % ---------------- Row 1: review actions ----------------
        y1 = 0.72;
        h1 = 0.20;

        uicontrol('Parent',controlPanel,'Style','text','String','Review', ...
            'Units','normalized','Position',[0.005 y1 0.040 h1], ...
            'BackgroundColor',bg,'ForegroundColor',labelColor, ...
            'FontWeight','bold','HorizontalAlignment','left');

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Spike', ...
            'Units','normalized','Position',[0.050 y1 0.055 h1], ...
            'BackgroundColor',[0.88 0.96 0.88], ...
            'Callback',@(src,event)setLabelAndNext(1));

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','No spike', ...
            'Units','normalized','Position',[0.110 y1 0.070 h1], ...
            'BackgroundColor',[0.98 0.90 0.90], ...
            'Callback',@(src,event)setLabelAndNext(0));

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Unsure', ...
            'Units','normalized','Position',[0.185 y1 0.060 h1], ...
            'BackgroundColor',[0.97 0.95 0.86], ...
            'Callback',@(src,event)setLabelAndNext(NaN));

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Save review', ...
            'Units','normalized','Position',[0.250 y1 0.067 h1], ...
            'TooltipString','Save review state and MAT/CSV/XLSX tables; event export is a separate action', ...
            'Callback',@(src,event)saveReview());

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Save + quit', ...
            'Units','normalized','Position',[0.322 y1 0.080 h1], ...
            'TooltipString','Save review state and tables, then close the reviewer', ...
            'Callback',@(src,event)saveAndQuit());

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','mbrowse', ...
            'Units','normalized','Position',[0.615 y1 0.070 h1], ...
            'TooltipString','Export reviewed events to EVE only and open mbrowse; review edits remain in memory', ...
            'Callback',@(src,event)openMbrowse());

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Plots', ...
            'Units','normalized','Position',[0.420 y1 0.055 h1], ...
            'TooltipString','Open or bring forward the standalone time, GFP, and sensor-map plots', ...
            'Callback',@(src,event)openReviewPlotWindow());

        exportReviewedEveBtn = uicontrol('Parent',controlPanel,'Style','pushbutton','String','Export reviewed EVE', ...
            'Units','normalized','Position',[0.485 y1 0.125 h1], ...
            'TooltipString','Write only reviewed spike/no-spike events to .eve; use Save review to persist review edits', ...
            'Callback',@(src,event)exportReviewedEveOnly());

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Quit no save', ...
            'Units','normalized','Position',[0.690 y1 0.095 h1], ...
            'TooltipString','Close without saving review edits; any exported EVE files are kept', ...
            'Callback',@(src,event)quitWithoutSaving());

        % ---------------- Row 2: navigation ----------------
        y2 = 0.22;
        h2 = 0.18;

        uicontrol('Parent',controlPanel,'Style','text','String','Navigate', ...
            'Units','normalized','Position',[0.005 y2 0.050 h2], ...
            'BackgroundColor',bg,'ForegroundColor',labelColor, ...
            'FontWeight','bold','HorizontalAlignment','left');

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Back', ...
            'Units','normalized','Position',[0.060 y2 0.050 h2], ...
            'Callback',@(src,event)goBack());

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Next', ...
            'Units','normalized','Position',[0.115 y2 0.050 h2], ...
            'Callback',@(src,event)goNext());

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Next unrev', ...
            'Units','normalized','Position',[0.170 y2 0.075 h2], ...
            'Callback',@(src,event)jumpToNextUnreviewed());

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Jump #', ...
            'Units','normalized','Position',[0.250 y2 0.060 h2], ...
            'Callback',@(src,event)jumpToEventNumber());

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Prev spike', ...
            'Units','normalized','Position',[0.315 y2 0.070 h2], ...
            'Callback',@(src,event)jumpToReviewedLabel(1, -1));

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Next spike', ...
            'Units','normalized','Position',[0.390 y2 0.070 h2], ...
            'Callback',@(src,event)jumpToReviewedLabel(1, +1));

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Prev no', ...
            'Units','normalized','Position',[0.465 y2 0.060 h2], ...
            'Callback',@(src,event)jumpToReviewedLabel(0, -1));

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Next no', ...
            'Units','normalized','Position',[0.530 y2 0.060 h2], ...
            'Callback',@(src,event)jumpToReviewedLabel(0, +1));

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','High-p unrev', ...
            'Units','normalized','Position',[0.595 y2 0.085 h2], ...
            'Callback',@(src,event)jumpToHighestProbUnreviewed());

        % ---------------- Row 3: display controls ----------------
        y3a = 0.46;
        y3b = 0.04;
        h3 = 0.13;

        uicontrol('Parent',controlPanel,'Style','text','String','Display', ...
            'Units','normalized','Position',[0.005 y3a 0.060 h3], ...
            'BackgroundColor',bg,'ForegroundColor',labelColor, ...
            'FontWeight','bold','HorizontalAlignment','left');

        uicontrol('Parent',controlPanel,'Style','text','String','Montage', ...
            'Units','normalized','Position',[0.070 y3a 0.050 h3], ...
            'BackgroundColor',bg,'HorizontalAlignment','right');

        montageDropdown = uicontrol('Parent',controlPanel,'Style','popupmenu', ...
            'String', opts.timeCourseMontages, ...
            'Value', state.montageIndex, ...
            'Units','normalized','Position',[0.125 y3a 0.145 h3], ...
            'Callback',@onMontageDropdown);

        uicontrol('Parent',controlPanel,'Style','text','String','GFP', ...
            'Units','normalized','Position',[0.280 y3a 0.030 h3], ...
            'BackgroundColor',bg,'HorizontalAlignment','right');

        gfpDropdown = uicontrol('Parent',controlPanel,'Style','popupmenu', ...
            'String', opts.gfpDisplayOptions, ...
            'Value', state.gfpIndex, ...
            'Units','normalized','Position',[0.315 y3a 0.075 h3], ...
            'Callback',@onGfpDropdown);

        uicontrol('Parent',controlPanel,'Style','text','String','Map', ...
            'Units','normalized','Position',[0.400 y3a 0.035 h3], ...
            'BackgroundColor',bg,'HorizontalAlignment','right');

        mapDropdown = uicontrol('Parent',controlPanel,'Style','popupmenu', ...
            'String', opts.sensorMapDisplayOptions, ...
            'Value', state.mapDisplayIndex, ...
            'Units','normalized','Position',[0.440 y3a 0.090 h3], ...
            'Callback',@onMapDropdown);

        uicontrol('Parent',controlPanel,'Style','text','String','Time', ...
            'Units','normalized','Position',[0.540 y3a 0.035 h3], ...
            'BackgroundColor',bg,'HorizontalAlignment','right');

        timeAxisDropdown = uicontrol('Parent',controlPanel,'Style','popupmenu', ...
            'String', opts.timeAxisDisplayOptions, ...
            'Value', state.timeAxisIndex, ...
            'Units','normalized','Position',[0.580 y3a 0.105 h3], ...
            'Callback',@onTimeAxisDropdown);

        eventTimingDropdown = uicontrol('Parent',controlPanel,'Style','popupmenu', ...
            'String', opts.eventTimingModeOptions, ...
            'Units','normalized','Position',[0.700 y3a 0.115 h3], ...
            'Value', state.eventTimingIndex, ...
            'BackgroundColor','w', ...
            'TooltipString','Choose candidate time, GFP peak, or GFP-anchored spike onset for markers and EVE export.', ...
            'Callback',@onEventTimingDropdown);

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Prob plot', ...
            'Units','normalized','Position',[0.860 y1 0.060 h1], ...
            'TooltipString','Show Model P over the scanned recording interval', ...
            'Callback',@(src,event)openProbabilityPlot());

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Table', ...
            'Units','normalized','Position',[0.795 y1 0.055 h1], ...
            'TooltipString','Open or bring forward the standalone candidate table', ...
            'Callback',@(src,event)openNavigatorWindow());

        uicontrol('Parent',controlPanel,'Style','text','String','Trace Win', ...
            'Units','normalized','Position',[0.070 y3b 0.060 h3], ...
            'BackgroundColor',bg,'HorizontalAlignment','right');

        winStartEdit = uicontrol('Parent',controlPanel,'Style','edit', ...
            'String', sprintf('%.15g', opts.traceWinSec(1)), ...
            'Units','normalized','Position',[0.135 y3b 0.045 h3], ...
            'BackgroundColor','w', ...
            'Callback',@onReviewWindowEdit);

        winEndEdit = uicontrol('Parent',controlPanel,'Style','edit', ...
            'String', sprintf('%.15g', opts.traceWinSec(2)), ...
            'Units','normalized','Position',[0.185 y3b 0.045 h3], ...
            'BackgroundColor','w', ...
            'Callback',@onReviewWindowEdit);

        uicontrol('Parent',controlPanel,'Style','text','String','Map Win', ...
            'Units','normalized','Position',[0.245 y3b 0.055 h3], ...
            'BackgroundColor',bg,'HorizontalAlignment','right');

        mapWinStartEdit = uicontrol('Parent',controlPanel,'Style','edit', ...
            'String', sprintf('%.2f', opts.sensorMapWinSec(1)), ...
            'Units','normalized','Position',[0.305 y3b 0.045 h3], ...
            'BackgroundColor','w', ...
            'Callback',@onSensorMapWindowEdit);

        mapWinEndEdit = uicontrol('Parent',controlPanel,'Style','edit', ...
            'String', sprintf('%.2f', opts.sensorMapWinSec(2)), ...
            'Units','normalized','Position',[0.355 y3b 0.045 h3], ...
            'BackgroundColor','w', ...
            'Callback',@onSensorMapWindowEdit);

        uicontrol('Parent',controlPanel,'Style','text','String','Amp', ...
            'Units','normalized','Position',[0.425 y3b 0.035 h3], ...
            'BackgroundColor',bg,'HorizontalAlignment','right');

        ampScaleEdit = uicontrol('Parent',controlPanel,'Style','edit', ...
            'String', sprintf('%.2f', opts.timeCourseAmpMultiplier), ...
            'Units','normalized','Position',[0.465 y3b 0.055 h3], ...
            'BackgroundColor','w', ...
            'Callback',@onTimeCourseScaleEdit);

        uicontrol('Parent',controlPanel,'Style','text','String','Gap', ...
            'Units','normalized','Position',[0.535 y3b 0.035 h3], ...
            'BackgroundColor',bg,'HorizontalAlignment','right');

        traceGapEdit = uicontrol('Parent',controlPanel,'Style','edit', ...
            'String', sprintf('%.2f', opts.timeCourseOffset), ...
            'Units','normalized','Position',[0.575 y3b 0.055 h3], ...
            'BackgroundColor','w', ...
            'Callback',@onTimeCourseScaleEdit);

        listedMarkersCheckbox = uicontrol('Parent',controlPanel,'Style','checkbox','String','Listed marks', ...
            'Units','normalized','Position',[0.650 y3b 0.100 h3], ...
            'Value', double(opts.showListedEventMarkers), ...
            'BackgroundColor',bg, ...
            'Callback',@onListedMarkersCheckbox);

        autoSpikeMarkersCheckbox = uicontrol('Parent',controlPanel,'Style','checkbox','String','Auto marks', ...
            'Units','normalized','Position',[0.755 y3b 0.110 h3], ...
            'Value', double(opts.showAutoSpikeEventMarkers), ...
            'BackgroundColor',bg, ...
            'TooltipString','Overlay all current auto-spike events using the selected candidate/GFP/onset timing', ...
            'Callback',@onAutoSpikeMarkersCheckbox);


        % Compact, consistent typography across the control bar.
        set(findall(controlPanel, 'Type', 'uicontrol'), 'FontSize', 8);
    end

    function createReviewPlotAxes()
        % Keep the recording controls under the waveform, outside the sensor map.
        waveformPos = opts.axTimePos;
        waveformPos(2) = 0.10 + 0.90*waveformPos(2);
        waveformPos(4) = 0.90*waveformPos(4);
        controlPos = @(x,y,w,h)[waveformPos(1) + x*waveformPos(3), y, w*waveformPos(3), h];
        axTime = axes('Parent', plotPanel, 'Units', 'normalized', 'Position', waveformPos);
        axGfp = axes('Parent', plotPanel, 'Units', 'normalized', 'Position', opts.axGfpPos);
        axMap = axes('Parent', plotPanel, 'Units', 'normalized', 'Position', opts.axMapPos);
        lastSample = size(dataMat, 2);
        travel = max(1, lastSample - 1);
        timeSlider = uicontrol(plotPanel, 'Style', 'slider', 'Units', 'normalized', ...
            'Position', controlPos(0, 0.060, 1.00, 0.029), 'Min', 1, 'Max', max(2, lastSample), ...
            'Value', min(lastSample, max(1, eventSampleLocal(state.i))), ...
            'SliderStep', min(1, [FsReview 5*FsReview]/travel), ...
            'TooltipString', 'Browse continuously in recording time', ...
            'Callback', @(src,~)browseAtSample(round(get(src, 'Value'))));
        uicontrol(plotPanel, 'Style', 'text', 'Units', 'normalized', ...
            'Position', controlPos(0, 0.012, 0.100, 0.039), 'String', 'Go to (s)', ...
            'BackgroundColor', 'w', 'HorizontalAlignment', 'right');
        jumpTimeEdit = uicontrol(plotPanel, 'Style', 'edit', 'Units', 'normalized', ...
            'Position', controlPos(0.107, 0.012, 0.115, 0.039), 'BackgroundColor', 'w', ...
            'TooltipString', 'Enter recording seconds (20.2) or start, end (20.2, 22.5), then press Enter.', ...
            'Callback', @jumpToRecordingTime);
        selectWindowButton = uicontrol(plotPanel, 'Style', 'pushbutton', 'Units', 'normalized', ...
            'Position', controlPos(0.233, 0.012, 0.160, 0.039), 'String', 'Select window', ...
            'Callback', @selectRecordingWindow);
        checkModelButton = uicontrol(plotPanel, 'Style', 'pushbutton', 'Units', 'normalized', ...
            'Position', controlPos(0.404, 0.012, 0.137, 0.039), 'String', 'Check model', ...
            'Enable', 'off', 'Callback', @checkSelectedWindow);
        candidateViewButton = uicontrol(plotPanel, 'Style', 'pushbutton', 'Units', 'normalized', ...
            'Position', controlPos(0.552, 0.012, 0.162, 0.039), 'String', 'Candidate view', ...
            'Enable', 'off', 'Callback', @returnToCandidate);
        inspectionStatus = uicontrol(plotPanel, 'Style', 'text', 'Units', 'normalized', ...
            'Position', controlPos(0.892, 0.009, 0.210, 0.041), ...
            'BackgroundColor', 'w', 'HorizontalAlignment', 'left', 'FontSize', 8);
        uicontrol(plotPanel, 'Style', 'popupmenu', 'Units', 'normalized', ...
            'Position', controlPos(0.725, 0.012, 0.156, 0.039), ...
            'String', traceBandOptions, 'Value', traceBandChoice, ...
            'TooltipString', 'Display bandpass for traces, sensor map, and GFP. Off uses the usual review data.', ...
            'Callback', @onTraceBandpass);
        plotOwner = ancestor(axTime, 'figure');
        set(plotOwner, 'WindowButtonDownFcn', @startWindowDrag, ...
            'WindowButtonMotionFcn', @moveWindowDrag, 'WindowButtonUpFcn', @finishWindowDrag);
    end

    function onTraceBandpass(src, ~)
        if inspection.busy
            set(src, 'Value', traceBandChoice);
            return;
        end

        choice = get(src, 'Value');
        bands = {[], [1 70], [5 50]};
        if choice <= numel(bands)
            band = bands{choice};
        else
            initialBand = traceBandHz;
            if isempty(initialBand), initialBand = [1 min(70, FsReview/4)]; end
            answer = inputdlg({'Low cutoff (Hz)', 'High cutoff (Hz)'}, ...
                'Trace bandpass', 1, cellstr(num2str(initialBand(:))));
            if isempty(answer)
                set(src, 'Value', traceBandChoice);
                return;
            end
            band = str2double(answer).';
        end
        if ~isempty(band) && (~isreal(band) || any(~isfinite(band)) || ...
                band(1) <= 0 || band(2) <= band(1) || band(2) >= FsReview/2)
            set(src, 'Value', traceBandChoice);
            errordlg(sprintf('Use 0 < low < high < %.3g Hz.', FsReview/2), 'Trace bandpass');
            return;
        end

        traceBandHz = band;
        traceBandChoice = choice;
        if choice == 4
            traceBandOptions{4} = sprintf('Custom: %g-%g Hz...', band(1), band(2));
            set(src, 'String', traceBandOptions, 'Value', choice);
        end
        plotCurrent();
    end

    function selectRecordingWindow(~, ~)
        browseAtSample(round(get(timeSlider, 'Value')), inspection.viewCenterSec);
    end

    function jumpToRecordingTime(src, ~)
        if inspection.busy || probFigScoring, return; end
        timeText = strtrim(get(src, 'String'));
        if isempty(timeText), return; end

        try
            [centerSec, sample, interval] = recording_time_jump(timeText, FsReview, size(dataMat, 2));
        catch ME
            errordlg(ME.message, 'Invalid recording time');
            return;
        end

        inspection.dragStart = [];
        inspection.interval = interval;
        inspection.scores = [];
        set(timeSlider, 'Value', sample);
        browseAtSample(sample, centerSec);
    end

    function browseAtSample(sample, viewCenterSec)
        if inspection.busy, return; end
        if nargin < 2, viewCenterSec = []; end
        if isempty(inspection.center)
            owner = ancestor(axTime, 'figure');
            zoom(owner, 'off');
            pan(owner, 'off');
        end
        inspection.center = sample;
        inspection.viewCenterSec = viewCenterSec;
        inspection.mapSample = sample;
        inspection.row = state.i;
        drawInspectionWindow();
        updateProbabilityCursor();
    end

    function drawInspectionWindow()
        lastSample = size(dataMat, 2);
        if isempty(inspection.viewCenterSec)
            offsets = round(opts.traceWinSec * FsReview);
            count = min(lastSample, max(2, diff(offsets) + 1));
            start = max(1, min(lastSample - count + 1, inspection.center + offsets(1)));
            samples = start:(start + count - 1);
            limits = (samples([1 end]) - 1) / FsReview;
        else
            [samples, limits] = centered_inspection_window(inspection.viewCenterSec, ...
                inspection.interval, opts.traceWinSec, FsReview, lastSample);
        end
        t = (samples - 1) / FsReview;
        [waveforms, traceLabels, traceNotice] = review_timecourses(samples, megModelIdx);
        displayOpts = opts;
        displayOpts.currentTimeAxisLabel = 'Seconds from start of recording';
        displayOpts.currentListedEventPlotX = [];
        displayOpts.currentAutoSpikeEventPlotX = [];
        if opts.showListedEventMarkers
            if isfield(state, 'navigatorListedIdx')
                listed = state.navigatorListedIdx;
            else
                listed = apply_navigator_filter((1:height(Tfull))', state.navigatorAutoFbFilter);
            end
            marks = (double(eventSampleLocal(listed)) - 1) / FsReview;
            displayOpts.currentListedEventPlotX = marks(marks >= t(1) & marks <= t(end));
        end
        axis(axTime, 'on');
        plot_selected_timecourses(axTime, t, waveforms, traceLabels, [], [], '', '', displayOpts, traceNotice);
        xlim(axTime, limits);
        disableDefaultInteractivity(axTime);
        limits = ylim(axTime);
        inspection.shade = patch('Parent', axTime, 'XData', repmat(t(1), 1, 4), ...
            'YData', limits([1 1 2 2]), 'FaceColor', [0.10 0.55 0.76], ...
            'FaceAlpha', 0.22, 'EdgeColor', 'none', 'PickableParts', 'none', 'HitTest', 'off', 'Visible', 'off');
        inspection.intervalEdges = line('Parent', axTime, ...
            'XData', [t(1) t(1) NaN t(1) t(1)], 'YData', [limits NaN limits], ...
            'Color', [0.04 0.36 0.56], 'LineStyle', '--', 'LineWidth', 1.5, ...
            'PickableParts', 'none', 'HitTest', 'off', 'Visible', 'off');
        inspection.mapMarker = line('Parent', axTime, ...
            'XData', [t(1) t(1)], 'YData', limits, 'Color', [0.00 0.38 0.32], ...
            'LineWidth', 1.6, 'PickableParts', 'none', 'HitTest', 'off', 'Visible', 'off');
        drawInspectionScores();
        drawInspectionSensorMap();
        showWindowSelection(inspection.interval);
    end

    function startWindowDrag(owner, ~)
        if inspection.busy || isempty(inspection.center) || ~strcmp(get(owner, 'SelectionType'), 'normal')
            return;
        end
        hit = hittest(owner);
        if ~isequal(hit, axTime) && ~isequal(ancestor(hit, 'axes'), axTime), return; end
        cursor = get(axTime, 'CurrentPoint');
        xb = xlim(axTime);
        yb = ylim(axTime);
        if cursor(1, 1) < xb(1) || cursor(1, 1) > xb(2) || ...
                cursor(1, 2) < yb(1) || cursor(1, 2) > yb(2)
            return;
        end
        inspection.dragStart = waveformCursorSeconds();
        showWindowSelection([inspection.dragStart inspection.dragStart]);
    end

    function moveWindowDrag(~, ~)
        if isempty(inspection.dragStart), return; end
        showWindowSelection(sort([inspection.dragStart waveformCursorSeconds()]));
    end

    function finishWindowDrag(~, ~)
        if isempty(inspection.dragStart), return; end
        interval = sort([inspection.dragStart waveformCursorSeconds()]);
        inspection.dragStart = [];
        inspection.mapSample = round(mean(interval) * FsReview) + 1;
        if interval(1) < interval(2)
            inspection.interval = interval;
            inspection.scores = [];
            drawInspectionScores();
        end
        drawInspectionSensorMap();
        showWindowSelection(inspection.interval);
    end

    function drawInspectionSensorMap()
        nSamples = size(dataMat, 2);
        c = min(nSamples, max(1, inspection.mapSample));
        offsets = round(opts.reviewWinSec * FsReview);
        idx = max(1, c + offsets(1)):min(nSamples, c + offsets(2));
        if numel(idx) < 2
            idx = max(1, c - 1):min(nSamples, c + 1);
        end
        t = (idx - c) / FsReview;
        [Xmeg, filterNotice] = review_trace_samples(megModelIdx, idx);
        XmegZ = scale_review_meg(Xmeg, mu, sig);
        mapTime = (c - 1) / FsReview;
        pOverlay = NaN;
        if ~isempty(inspection.scores) && ~isempty(inspection.scores.centerTimeSec)
            [delta, nearest] = min(abs(inspection.scores.centerTimeSec - mapTime));
            if delta <= 0.5/FsReview
                pOverlay = inspection.scores.probSpike(nearest);
            end
        end
        drawSensorMap(t, XmegZ, c - idx(1) + 1, pOverlay, mapTime, filterNotice);
    end

    function drawSensorMap(t, XmegZ, iPeak, pOverlay, mapTime, filterNotice)
        try
            mapMode = lower(char(string(opts.sensorMapDisplayType)));
            switch mapMode
                case 'signed topomap'
                    plot_sensor_topomap_at_peak(axMap, XmegZ, layout, iPeak, 'signed', opts);
                case 'abs topomap'
                    plot_sensor_topomap_at_peak(axMap, XmegZ, layout, iPeak, 'abs', opts);
                otherwise
                    mapMask = t >= opts.sensorMapWinSec(1) & t <= opts.sensorMapWinSec(2);
                    if ~any(mapMask) || (~isempty(mapTime) && nnz(mapMask) < 2)
                        mapMask = true(size(t));
                    end
                    tMap = t(mapMask);
                    mapIdx = select_sensor_map_channels(layout.label, opts.sensorMapSensorType);
                    if isempty(mapIdx)
                        warning('No channels found for sensorMapSensorType=%s. Using all MEG channels.', ...
                            opts.sensorMapSensorType);
                        mapIdx = 1:size(XmegZ, 1);
                    end
                    mapLayout = layout;
                    mapLayout.label = layout.label(mapIdx);
                    mapLayout.pos = layout.pos(mapIdx, :);
                    Xmap = XmegZ(mapIdx, mapMask);

                    if strcmp(mapMode, 'confidence overlay') && (isempty(mapTime) || isfinite(pOverlay))
                        plot_sensor_confidence_overlay_map(axMap, tMap, Xmap, mapLayout, pOverlay, opts);
                    else
                        plot_sensor_waveform_map_mbrowse(axMap, tMap, Xmap, mapLayout, opts);
                        bounds = opts.sensorMapWinSec;
                        if ~isempty(mapTime), bounds = tMap([1 end]); end
                        title(axMap, sprintf('Sensor waveform map %.2f to %.2f s', bounds));
                    end
            end
            bandLabel = display_band_label(filterNotice);
            if ~isempty(mapTime) || ~isempty(bandLabel)
                mapTitle = get(get(axMap, 'Title'), 'String');
                if ~isempty(mapTime)
                    mapTitle = sprintf('%s | t = %.3f s', mapTitle, mapTime);
                end
                title(axMap, [mapTitle bandLabel]);
            end
        catch ME
            cla(axMap);
            text(axMap, 0.5, 0.5, sprintf('Sensor map skipped\n%s', ME.message), ...
                'Units', 'normalized', 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'middle', 'Interpreter', 'none', 'FontSize', 8);
            axis(axMap, 'off');
            warning('Sensor map plotting failed, but time courses/GFP should still display.\n%s', ME.message);
        end
    end

    function t = waveformCursorSeconds()
        point = get(axTime, 'CurrentPoint');
        bounds = xlim(axTime);
        bounds(1) = max(0, bounds(1));
        bounds(2) = min((size(dataMat, 2) - 1) / FsReview, bounds(2));
        t = round(min(bounds(2), max(bounds(1), point(1, 1))) * FsReview) / FsReview;
    end

    function showWindowSelection(interval)
        if isempty(inspectionStatus) || ~isgraphics(inspectionStatus), return; end
        set(checkModelButton, 'Enable', 'off');
        if isempty(inspection.center)
            for overlay = {inspection.shade, inspection.mapMarker, inspection.intervalEdges}
                if isgraphics(overlay{1}), set(overlay{1}, 'Visible', 'off'); end
            end
            set(candidateViewButton, 'Enable', 'off');
            set(inspectionStatus, 'String', '');
            return;
        end
        set(candidateViewButton, 'Enable', 'on');
        mapTime = (inspection.mapSample - 1) / FsReview;
        set(inspection.mapMarker, 'Visible', 'on', 'XData', [mapTime mapTime]);
        if isempty(interval)
            set(inspection.shade, 'Visible', 'off');
            set(inspection.intervalEdges, 'Visible', 'off');
            if isempty(inspection.viewCenterSec)
                set(inspectionStatus, 'String', 'Drag on traces');
            else
                set(inspectionStatus, 'String', sprintf('%.3f s', inspection.viewCenterSec));
            end
        else
            set(inspection.shade, 'Visible', 'on', 'XData', interval([1 2 2 1]));
            set(inspection.intervalEdges, 'Visible', 'on', ...
                'XData', [interval(1) interval(1) NaN interval(2) interval(2)]);
            set(inspectionStatus, 'String', sprintf('%.3f - %.3f s', interval));
            if isempty(inspection.dragStart) && ~isempty(modelFile) && ~inspection.busy
                set(checkModelButton, 'Enable', 'on');
            end
        end
    end

    function drawInspectionScores()
        if isempty(inspection.scores)
            cla(axGfp, 'reset');
            axis(axGfp, 'off');
            text(axGfp, 0.5, 0.5, 'Select a window to check model scores', ...
                'Units', 'normalized', 'HorizontalAlignment', 'center');
            return;
        end
        draw_model_score_trace(axGfp, inspection.scores, 'Inspection', inspection.interval, '.-');
        set(axGfp, 'FontSize', 7);
    end

    function checkSelectedWindow(~, ~)
        if inspection.busy || probFigScoring || isempty(inspection.interval), return; end
        inspection.busy = true;
        cleanup = onCleanup(@finishInspectionCheck); %#ok<NASGU>
        set([timeSlider jumpTimeEdit selectWindowButton checkModelButton candidateViewButton], 'Enable', 'off');
        set(inspectionStatus, 'String', 'Checking model...');
        drawnow limitrate nocallbacks;
        try
            scores = scoreRecordingInterval(inspection.interval, @showInspectionProgress);
            if ~isempty(axGfp) && isgraphics(axGfp) && ~isempty(inspection.center) && inspection.row == state.i
                inspection.scores = scores;
                drawInspectionScores();
                if strcmpi(opts.sensorMapDisplayType, 'confidence overlay'), drawInspectionSensorMap(); end
            end
        catch ME
            if ~isempty(axGfp) && isgraphics(axGfp), errordlg(ME.message, 'Model check failed'); end
        end
    end

    function scores = scoreRecordingInterval(interval, callback, scoreModelFile)
        if nargin < 3, scoreModelFile = modelFile; end
        assert(isfile(scoreModelFile), 'SpikeScout:ModelUnavailable', ...
            'The original model file is unavailable:\n%s', scoreModelFile);
        scanOpts = opts6;
        scanOpts.inspectOnly = true;
        scanOpts.inspectOriginalScan = isempty(interval);
        if ~isempty(interval)
            scanOpts.tStartSec = interval(1);
            scanOpts.tEndSec = interval(2);
            bounds = originalScanInterval();
            if ~isfield(scanOpts, 'scanFirstCenterSampleLocal') && ~isempty(bounds)
                scanOpts.scanFirstCenterSampleLocal = round(bounds(1) * FsEventLocal) + 1;
            end
        end
        scanOpts.progressCallback = callback;
        if isfield(opts6, 'datasetFile') && isfile(opts6.datasetFile)
            scanOpts.datasetFileOverride = opts6.datasetFile;
        end
        [~, scores] = Run_Model_On_One_Raw(rawFile, scoreModelFile, step6Dir, scanOpts);
        assert(valid_scan_score_trace(scores), 'SpikeScout:ScanScores', ...
            'The detector did not return a valid score trace.');
    end

    function showInspectionProgress(fraction, ~)
        if ~isempty(inspectionStatus) && isgraphics(inspectionStatus)
            set(inspectionStatus, 'String', sprintf('Checking model %d%%', round(100*fraction)));
            drawnow limitrate nocallbacks;
        end
    end

    function finishInspectionCheck()
        inspection.busy = false;
        if ~isempty(timeSlider) && isgraphics(timeSlider)
            set([timeSlider jumpTimeEdit selectWindowButton], 'Enable', 'on');
            if isempty(inspection.center) || inspection.row ~= state.i
                plotCurrent();
            else
                showWindowSelection(inspection.interval);
            end
        end
    end

    function resetInspection()
        if isempty(inspection.center), return; end
        inspection.center = [];
        inspection.viewCenterSec = [];
        inspection.mapSample = [];
        inspection.dragStart = [];
        inspection.interval = [];
        inspection.scores = [];
        if ~isempty(axTime) && isgraphics(axTime), enableDefaultInteractivity(axTime); end
        if ~isempty(axGfp) && isgraphics(axGfp), cla(axGfp, 'reset'); end
        showWindowSelection([]);
    end

    function returnToCandidate(~, ~)
        if inspection.busy, return; end
        resetInspection();
        plotCurrent();
    end

    function [Xdisp, labels, notice] = review_timecourses(samples, fallbackRows)
        notice = {};
        montage = opts.timeCourseSensorType;
        isEegMontage = any(strcmpi(montage, {'Bipolar-NegativeUp', ...
            'EEG MCW montage NegativeUp', 'EEGMCW montage NegativeUp', 'Transverse_NegativeUp'}));
        if isEegMontage
            [traceData, filterNotice] = review_trace_samples(1:numel(chanLabels), samples);
            [Xraw, labels, missing] = SpikeScout_EEG_Montage_Traces( ...
                traceData, chanLabels, montage, opts.eegChannelMap);
            isMissing = ismember(labels, missing) | all(~isfinite(Xraw), 2);
            notice = eeg_montage_notice(chanLabels, labels, isMissing, opts.eegChannelMap);
            labels(isMissing) = strcat(labels(isMissing), ' (missing)');
        else
            rows = select_timecourse_channels(chanLabels, montage, layout, opts);
            if isempty(rows), rows = fallbackRows; end
            if numel(rows) > opts.maxTimeCourseChannels
                rows = rows(1:opts.maxTimeCourseChannels);
            end
            [Xraw, filterNotice] = review_trace_samples(rows, samples);
            labels = chanLabels(rows);
        end
        if ~isempty(filterNotice)
            notice = [notice(:); {filterNotice}];
        end
        Xdisp = robust_display_scale(Xraw, opts.timeCourseScaleMode, ...
            opts.timeCourseScalePrctile, opts.timeCourseManualScale, opts.timeCourseAmpMultiplier);
        isStim = review_stim_rows(labels);
        if any(isStim)
            pulses = single(Xraw(isStim, :));
            pulses = pulses - median(pulses, 2, 'omitnan');
            scale = max(abs(pulses), [], 2);
            scale(~isfinite(scale) | scale == 0) = 1;
            Xdisp(isStim, :) = pulses ./ scale .* opts.timeCourseAmpMultiplier;
        end
    end

    function [X, notice] = review_trace_samples(rows, samples)
        X = dataMat(rows, samples);
        notice = '';
        if isempty(traceBandHz), return; end

        % Only the plotted copy is filtered. Read the original FIF samples
        % so a wide display band can replace the usual review bandpass.
        analog = ~review_stim_rows(chanLabels(rows));
        if ~any(analog), return; end
        try
            X(analog, :) = read_review_bandpass(rawFile, hdr, chanLabels(rows(analog)), ...
                samples, FsReview, size(dataMat, 2), traceBandHz);
        catch ME
            notice = 'Trace BP unavailable. Showing usual review data.';
            warning('SpikeScout:TraceBandpass', '%s\n%s', notice, ME.message);
        end
    end

    function label = display_band_label(filterNotice)
        if isempty(traceBandHz)
            label = '';
        elseif isempty(filterNotice)
            label = sprintf(' | BP %g-%g Hz', traceBandHz);
        else
            label = ' | BP unavailable';
        end
    end

    function plotCurrent()
        if inspection.busy, return; end
        if ~isempty(inspection.center)
            if inspection.row == state.i
                drawInspectionWindow();
                return;
            end
            resetInspection();
        end

        ownProgress = ~is_ui_progress_active();
        if ownProgress
            start_ui_progress(sprintf('Updating event %d...', state.i), 0.03);
        end

        try

            if state.i < 1
                state.i = 1;
            end

            if state.i > height(Tfull)
                state.i = height(Tfull);
            end

            % Navigation and labeling remain usable if the optional plot
            % window is closed. The Plots button recreates all three axes.
            plotsAvailable = ~isempty(axTime) && ishandle(axTime) && ...
                ~isempty(axGfp) && ishandle(axGfp) && ...
                ~isempty(axMap) && ishandle(axMap);
            if ~plotsAvailable
                updateProbabilityNavigator();
                updateReviewNavigator();
                if ownProgress
                    finish_ui_progress(sprintf('Event %d table selection updated.', state.i));
                end
                return;
            end

            c = eventSampleLocal(state.i);
            if ~isempty(timeSlider) && isgraphics(timeSlider)
                set(timeSlider, 'Value', min(size(dataMat, 2), max(1, c)));
            end

            nPre  = round(abs(opts.reviewWinSec(1)) * FsReview);
            nPost = round(abs(opts.reviewWinSec(2)) * FsReview);

            idx = (c-nPre):(c+nPost);

            if min(idx) < 1 || max(idx) > size(dataMat,2)
                warning('Candidate window outside range.');
                if ownProgress
                    fail_ui_progress(sprintf('Event %d is outside the data range.', state.i));
                end
                return;
            end

            update_ui_progress(0.12, 'Loading event data...');
            t = ((idx(:) - c) ./ FsReview)';
            eventTimeSec = get_export_display_time_sec(state.i);
            [tPlot, eventPlotX, timeAxisLabel] = make_display_time_axis(t, eventTimeSec, opts);
            traceOffsets = round(opts.traceWinSec * FsReview);
            traceIdx = max(1, c + traceOffsets(1)):min(size(dataMat, 2), c + traceOffsets(2));
            traceTime = make_display_time_axis((traceIdx - c) ./ FsReview, eventTimeSec, opts);
            opts.currentEventPlotX = eventPlotX;
            opts.currentTimeAxisRange = traceTime([1 end]);
            opts.currentTimeAxisLabel = timeAxisLabel;

            %% --------------------------------------------------------------------
            % MEG-only data for GFP and sensor-layout waveform map
            % ---------------------------------------------------------------------

            % Safety fallback if megModelIdx was not defined outside
            if ~exist('megModelIdx', 'var') || isempty(megModelIdx)
                chInfoLocal = get_channel_groups(chanLabels);
                megModelIdxLocal = chInfoLocal.megIdx;
                megModelIdxLocal = megModelIdxLocal(1:min(306, numel(megModelIdxLocal)));
            else
                megModelIdxLocal = megModelIdx;
            end

            XmegZ = scale_review_meg(dataMat(megModelIdxLocal, idx), mu, sig);
            update_ui_progress(0.28, 'Preparing event traces...');

            %% --------------------------------------------------------------------
            % Time-course panel: selected sensor type, e.g. MAG + ECG
            % ---------------------------------------------------------------------

            try
                [XtcDisp, tcLabels, traceNotice] = review_timecourses(traceIdx, megModelIdxLocal);
            catch ME
                warning('Could not select montage %s. Falling back to mag_ecg.\n%s', ...
                    opts.timeCourseSensorType, ME.message);
                opts.timeCourseSensorType = 'mag_ecg';
                [XtcDisp, tcLabels, traceNotice] = review_timecourses(traceIdx, megModelIdxLocal);
            end

            %% --------------------------------------------------------------------
            % GFP from MEG only
            % ---------------------------------------------------------------------

            gfp = sqrt(mean(XmegZ.^2, 1));
            [regionGfp, regionNames] = compute_regional_gfp(XmegZ, layout);

            % Local GFP peak around event, mainly for visual reference
            peakLo = max(1, round((opts.peakSearchSec(1) - opts.reviewWinSec(1)) * FsReview));
            peakHi = min(numel(t), round((opts.peakSearchSec(2) - opts.reviewWinSec(1)) * FsReview));

            if peakHi > peakLo
                [~, iLocal] = max(gfp(peakLo:peakHi));
                iPeak = peakLo + iLocal - 1;
            else
                iPeak = nearest_idx(t, 0);
            end

            iZero = nearest_idx(t, 0);

            [gfpPlot, gfpName] = select_gfp_trace(gfp, regionGfp, regionNames, opts.gfpDisplayType);

            iPeakPlot = iPeak;
            if peakHi > peakLo && numel(gfpPlot) >= peakHi
                gfpLocal = gfpPlot(peakLo:peakHi);
                if any(isfinite(gfpLocal))
                    [~, iLocalPlot] = max(gfpLocal);
                    iPeakPlot = peakLo + iLocalPlot - 1;
                end
            end

            % Plot the same cached timing used by the table and EVE export.
            ensure_gfp_snap_for_rows(state.i);
            snapSampleLocal = eventSampleLocalGfpPeak(state.i);
            if isfinite(snapSampleLocal) && snapSampleLocal >= idx(1) && snapSampleLocal <= idx(end)
                iPeakPlot = round(snapSampleLocal - idx(1) + 1);
            end
            onsetSampleLocal = eventSampleLocalSpikeOnset(state.i);
            iOnsetPlot = NaN;
            if isfinite(onsetSampleLocal) && onsetSampleLocal >= idx(1) && onsetSampleLocal <= idx(end)
                iOnsetPlot = round(onsetSampleLocal - idx(1) + 1);
            end

            modeNow = normalize_event_timing_mode(state.eventTimingMode);
            if strcmp(modeNow, 'spike_onset')
                if isfinite(iOnsetPlot)
                    eventPlotX = tPlot(iOnsetPlot);
                else
                    eventPlotX = tPlot(iPeakPlot);
                end
                opts.currentEventPlotX = eventPlotX;
            elseif strcmp(modeNow, 'gfp_peak')
                eventPlotX = tPlot(iPeakPlot);
                opts.currentEventPlotX = eventPlotX;
            end

            opts.currentListedEventPlotX = compute_listed_event_plot_positions(c, eventTimeSec);
            opts.currentAutoSpikeEventPlotX = compute_auto_spike_event_plot_positions(c, eventTimeSec);
            update_ui_progress(0.48, 'Drawing time courses...');

            %% --------------------------------------------------------------------
            % Figure layout
            cla(axTime);
            % cla(axProb);
            cla(axGfp);
            cla(axMap);

            probTxt = '';
            if ismember('probSpike', Tfull.Properties.VariableNames)
                probTxt = sprintf(' | p=%.3f', Tfull.probSpike(state.i));
            end

            labelTxt = label_to_text(Tfull.reviewLabel(state.i));

            %% --------------------------------------------------------------------
            % Large selected time-course panel
            % ---------------------------------------------------------------------

            try
                plot_selected_timecourses( ...
                    axTime, traceTime, XtcDisp, tcLabels, ...
                    state.i, height(Tfull), probTxt, labelTxt, opts, traceNotice);
            catch ME
                warning('Could not plot montage %s. Falling back to MAG.\n%s', ...
                    opts.timeCourseSensorType, ME.message);

                opts.timeCourseSensorType = 'magonly';
                [XtcDisp, tcLabels, traceNotice] = review_timecourses(traceIdx, megModelIdxLocal);

                try
                    plot_selected_timecourses( ...
                        axTime, traceTime, XtcDisp, tcLabels, ...
                        state.i, height(Tfull), probTxt, labelTxt, opts, traceNotice);
                catch ME2
                    axes(axTime);
                    cla(axTime);
                    text(0.5, 0.5, sprintf('Time-course plot failed\n%s', ME2.message), ...
                        'HorizontalAlignment','center', ...
                        'VerticalAlignment','middle', ...
                        'Interpreter','none', ...
                        'FontSize',8);
                    axis(axTime, 'off');
                    warning('Fallback time-course plot failed.\n%s', ME2.message);
                end
            end
            updateProbabilityNavigator();
            update_ui_progress(0.62, 'Drawing GFP...');
            drawnow;

            % Derive the displayed GFP and map from the bandpassed MEG copy.
            % Timing markers use the event analysis above.
            XmegDisplay = XmegZ;
            gfpDisplay = gfpPlot;
            megFilterNotice = '';
            if ~isempty(traceBandHz)
                [Xmeg, megFilterNotice] = review_trace_samples(megModelIdxLocal, idx);
                if isempty(megFilterNotice)
                    XmegDisplay = scale_review_meg(Xmeg, mu, sig);
                    [displayRegionGfp, displayRegionNames] = compute_regional_gfp(XmegDisplay, layout);
                    gfpDisplay = select_gfp_trace(sqrt(mean(XmegDisplay.^2, 1)), ...
                        displayRegionGfp, displayRegionNames, opts.gfpDisplayType);
                end
            end

            %% --------------------------------------------------------------------
            % GFP panel
            % ---------------------------------------------------------------------

            axes(axGfp);
            cla(axGfp);


            plot(tPlot, gfpDisplay, 'k', 'LineWidth', 1.2);
            hold on;
            xline(eventPlotX, 'g', 'LineWidth', 1.5, 'HandleVisibility','off');       % active/export time
            xline(tPlot(iPeakPlot), 'r--', 'LineWidth', 1.2, 'HandleVisibility','off'); % local selected-GFP peak
            scatter(tPlot(iPeakPlot), gfpDisplay(iPeakPlot), 50, 'r', 'filled', 'HandleVisibility','off');
            if isfinite(iOnsetPlot)
                xline(tPlot(iOnsetPlot), ':', 'Color', [0.10 0.35 0.85], 'LineWidth', 1.2, 'HandleVisibility','off');
                scatter(tPlot(iOnsetPlot), gfpDisplay(iOnsetPlot), 38, [0.10 0.35 0.85], 'filled', 'HandleVisibility','off');
            end
            scatter(tPlot(iZero), gfpDisplay(iZero), 35, 'g', 'filled', 'HandleVisibility','off');
            hold off;

            xlabel(timeAxisLabel);
            ylabel('GFP / normalized energy');

            if ismember('bestGfpRegion', Tfull.Properties.VariableNames) && ...
                    ismember('regionalityScore', Tfull.Properties.VariableNames)
                bestGfpName = char(string(Tfull.bestGfpRegion{state.i}));
                gfpTitle = sprintf('%s GFP | best=%s | reg=%.2f', ...
                    gfpName, bestGfpName, Tfull.regionalityScore(state.i));
            else
                gfpTitle = sprintf('%s GFP', gfpName);
            end
            title([gfpTitle display_band_label(megFilterNotice)], 'Interpreter','none');

            set(axGfp, 'FontSize', 7);
            grid on;
            update_ui_progress(0.74, 'Drawing sensor map...');
            drawnow;
            pOverlay = NaN;
            if ismember('probSpike', Tfull.Properties.VariableNames)
                pOverlay = double(Tfull.probSpike(state.i));
            end
            drawSensorMap(t, XmegDisplay, iPeak, pOverlay, [], megFilterNotice);

            % drawnow;
            update_ui_progress(0.90, 'Refreshing table selection...');
            updateProbabilityNavigator();
            updateReviewNavigator();
            drawnow;
            if ownProgress
                finish_ui_progress(sprintf('Event %d display updated.', state.i));
            end

        catch ME
            if ownProgress
                fail_ui_progress(sprintf('Event %d display update failed.', state.i));
            end
            fprintf(2, '\nplotCurrent failed:\n%s\n', ...
                getReport(ME, 'extended', 'hyperlinks', 'off'));

            if exist('axTime','var') && ~isempty(axTime) && isvalid(axTime)
                axes(axTime);
                cla(axTime);
                text(0.5, 0.5, sprintf('plotCurrent failed\n%s\n%s', ME.identifier, ME.message), ...
                    'Units','normalized', ...
                    'HorizontalAlignment','center', ...
                    'VerticalAlignment','middle', ...
                    'Interpreter','none', ...
                    'FontSize',8);
                axis(axTime, 'off');
            end

            if exist('axGfp','var') && ~isempty(axGfp) && isvalid(axGfp)
                axes(axGfp);
                cla(axGfp);
                text(0.5, 0.5, 'GFP skipped because plotCurrent failed', ...
                    'Units','normalized', ...
                    'HorizontalAlignment','center', ...
                    'VerticalAlignment','middle', ...
                    'Interpreter','none', ...
                    'FontSize',8);
                axis(axGfp, 'off');
            end

            if exist('axMap','var') && ~isempty(axMap) && isvalid(axMap)
                axes(axMap);
                cla(axMap);
                text(0.5, 0.5, 'Sensor map skipped because plotCurrent failed', ...
                    'Units','normalized', ...
                    'HorizontalAlignment','center', ...
                    'VerticalAlignment','middle', ...
                    'Interpreter','none', ...
                    'FontSize',8);
                axis(axMap, 'off');
            end

            drawnow;
        end

    end
    function openReviewPlotWindow()
        if ~isfield(opts, 'useSeparateReviewPlotFigure') || ...
                ~opts.useSeparateReviewPlotFigure
            figure(fig);
            return;
        end

        if ~isempty(plotFig) && ishandle(plotFig)
            figure(plotFig);
            return;
        end

        plotFig = figure('Name', sprintf('Review plots: %s', step6Base), ...
            'NumberTitle','off', ...
            'Tag','SpikeScoutReviewPlots', ...
            'MenuBar','none', ...
            'ToolBar','figure', ...
            'Color','w', ...
            'Units','normalized', ...
            'Position', opts.reviewPlotFigPosition, ...
            'WindowKeyPressFcn',@onKey, ...
            'CloseRequestFcn',@closeReviewPlotWindow);

        plotPanel = uipanel('Parent', plotFig, ...
            'Units','normalized', ...
            'Position', opts.standalonePlotPanelPos, ...
            'BackgroundColor','w', ...
            'BorderType','none');

        createReviewPlotAxes();

        installShortcutKeyHandlers();
        plotCurrent();
        figure(plotFig);
    end

    function closeReviewPlotWindow(src, ~)
        resetInspection();
        if nargin >= 1 && ~isempty(src) && ishandle(src)
            delete(src);
        end
        plotFig = [];
        plotPanel = [];
        axTime = [];
        axGfp = [];
        axMap = [];
    end

    function openNavigatorWindow()
        if ~isfield(opts, 'useSeparateNavigatorFigure') || ...
                ~opts.useSeparateNavigatorFigure
            figure(fig);
            return;
        end

        if ~isempty(navFig) && ishandle(navFig)
            figure(navFig);
            return;
        end

        navFig = figure('Name', sprintf('Candidate navigator: %s', step6Base), ...
            'NumberTitle','off', ...
            'Tag','SpikeScoutReviewNavigator', ...
            'MenuBar','none', ...
            'ToolBar','none', ...
            'Color',[0.965 0.965 0.965], ...
            'Units','normalized', ...
            'Position', opts.navigatorFigPosition, ...
            'WindowKeyPressFcn',@onKey, ...
            'CloseRequestFcn',@closeNavigatorWindow);

        navigatorPanel = uipanel('Parent', navFig, ...
            'Units','normalized', ...
            'Position', opts.separateNavigatorPanelPos, ...
            'BorderType','none', ...
            'BackgroundColor',[0.965 0.965 0.965]);

        opts.navigatorTablePosition = opts.separateNavigatorTablePosition;
        createReviewNavigator();
        updateReviewNavigator();
        installShortcutKeyHandlers();
        figure(navFig);
    end

    function closeNavigatorWindow(src, ~)
        if nargin >= 1 && ~isempty(src) && ishandle(src)
            delete(src);
        end
        navFig = [];
        navigatorPanel = [];
        navTable = [];
        autoFbDropdown = [];
        autoSpikeProbUseChk = [];
        autoSpikeProbEdit = [];
        autoSpikeScoreUseChk = [];
        autoSpikeScoreEdit = [];
        autoSpikeArtifactUseChk = [];
        autoSpikeArtifactEdit = [];
        autoSpikeTemplateUseChk = [];
        autoSpikeTemplateEdit = [];
        autoSpikeFocalityUseChk = [];
        autoSpikeFocalityEdit = [];
        autoSpikeClassicUseChk = [];
        autoSpikeClassicEdit = [];
        autoSpikeTransientUseChk = [];
        autoSpikeTransientEdit = [];
        autoSpikeExtentUseChk = [];
        autoSpikeExtentEdit = [];
        regionDropdown = [];
        autoSpikeDefaultsBtn = [];
        autoSpikePermissiveBtn = [];
        mergeDuplicateCheckbox = [];
        exportTableEveBtn = [];
        exportAllAutoEveBtn = [];
        navProgressText = [];
        navProgressTrack = [];
        navProgressFill = [];
    end

    function createReviewNavigator()

        try
            delete(allchild(navigatorPanel));
        catch
            delete(findall(navigatorPanel, 'Type', 'uitable'));
            delete(findall(navigatorPanel, 'Type', 'axes'));
            delete(findall(navigatorPanel, 'Type', 'uicontrol'));
        end

        navBg = [0.965 0.965 0.965];
        bandBg = [0.985 0.985 0.985];
        textColor = [0.15 0.15 0.15];
        mutedText = [0.38 0.38 0.38];
        accent = [0.00 0.30 0.48];
        btnBg = [0.985 0.985 0.985];
        try, set(navigatorPanel, 'BackgroundColor', navBg); catch, end

        filterOptions = opts.navigatorAutoFbFilterOptions;
        filterValue = find(strcmpi(filterOptions, state.navigatorAutoFbFilter), 1, 'first');
        if isempty(filterValue)
            filterValue = 1;
            state.navigatorAutoFbFilter = filterOptions{1};
        end

        % Header
        uicontrol('Parent', navigatorPanel, 'Style','text', ...
            'String','Candidates', ...
            'Units','normalized', 'Position',[0.025 0.944 0.210 0.034], ...
            'BackgroundColor',navBg, 'ForegroundColor',accent, ...
            'FontWeight','bold', 'FontSize',12, 'HorizontalAlignment','left');
        navProgressText = uicontrol('Parent', navigatorPanel, 'Style','text', ...
            'String','Export table = visible rows; all auto = every auto-spike row.', ...
            'Units','normalized', 'Position',[0.245 0.948 0.485 0.026], ...
            'BackgroundColor',navBg, 'ForegroundColor',mutedText, ...
            'HorizontalAlignment','left');
        uicontrol('Parent', navigatorPanel, 'Style','pushbutton', ...
            'String','Columns', ...
            'Units','normalized', 'Position',[0.745 0.940 0.115 0.040], ...
            'BackgroundColor',[0.92 0.94 0.98], ...
            'TooltipString','Choose which metrics are visible in the live table', ...
            'Callback', @chooseNavigatorColumns);
        uicontrol('Parent', navigatorPanel, 'Style','pushbutton', ...
            'String','Terms', ...
            'Units','normalized', 'Position',[0.875 0.940 0.100 0.040], ...
            'BackgroundColor',[0.88 0.94 0.98], ...
            'TooltipString','Open definitions for all table columns and scores', ...
            'Callback', @showNavigatorGlossary);

        % Filter/actions row
        uicontrol('Parent', navigatorPanel, 'Style','text', ...
            'String','Show', ...
            'Units','normalized', 'Position',[0.025 0.894 0.040 0.026], ...
            'BackgroundColor',navBg, 'ForegroundColor',mutedText, ...
            'HorizontalAlignment','left');
        autoFbDropdown = uicontrol('Parent', navigatorPanel, ...
            'Style','popupmenu', ...
            'String', filterOptions, ...
            'Value', filterValue, ...
            'Units','normalized', ...
            'Position',[0.070 0.887 0.235 0.038], ...
            'BackgroundColor','w', ...
            'Callback', @onAutoFbFilterChanged);
        mergeDuplicateCheckbox = uicontrol('Parent',navigatorPanel, ...
            'Style','checkbox', 'String','Merge duplicates', ...
            'Units','normalized', 'Position',[0.320 0.887 0.155 0.040], ...
            'Value', double(state.mergeDuplicateTimepoints), ...
            'BackgroundColor',navBg, ...
            'TooltipString', sprintf('Hide/export one candidate per %.0f ms active-time cluster within the selected list', opts.snapDedupWindowMs), ...
            'Callback',@onMergeDuplicateCheckbox);
        exportTableEveBtn = uicontrol('Parent', navigatorPanel, ...
            'Style','pushbutton', ...
            'String','Export table EVE', ...
            'Units','normalized', ...
            'Position',[0.490 0.887 0.205 0.040], ...
            'BackgroundColor',btnBg, ...
            'TooltipString','Write the visible event set to .eve only; review tables are not saved', ...
            'Callback', @exportTableNavigatorEve);
        exportAllAutoEveBtn = uicontrol('Parent', navigatorPanel, ...
            'Style','pushbutton', ...
            'String', auto_spike_export_label(), ...
            'Units','normalized', ...
            'Position',[0.710 0.887 0.265 0.040], ...
            'BackgroundColor',btnBg, ...
            'TooltipString','Export automatic spikes in the selected region to an EVE file', ...
            'Callback', @exportAutoSpikeEve);

        % Slim embedded progress bar for table refreshes, saves, and exports.
        navProgressTrack = uipanel('Parent', navigatorPanel, ...
            'Units','normalized', 'Position',[0.025 0.868 0.950 0.008], ...
            'BorderType','none', 'BackgroundColor',[0.84 0.86 0.88], ...
            'Visible','off');
        navProgressFill = uipanel('Parent', navProgressTrack, ...
            'Units','normalized', 'Position',[0 0 0.002 1], ...
            'BorderType','none', 'BackgroundColor',accent);

        % Auto-spike criteria band
        uicontrol('Parent', navigatorPanel, 'Style','text', 'String','', ...
            'Units','normalized', 'Position',[0.025 0.725 0.950 0.135], ...
            'BackgroundColor',bandBg);
        uicontrol('Parent', navigatorPanel, 'Style','text', ...
            'String','Auto-spike filters', ...
            'Units','normalized', 'Position',[0.040 0.827 0.190 0.026], ...
            'BackgroundColor',bandBg, 'ForegroundColor',textColor, ...
            'FontWeight','bold', 'HorizontalAlignment','left');
        autoSpikeScoreUseChk = uicontrol('Parent', navigatorPanel, 'Style','checkbox', 'String','', ...
            'Value', double(logical(opts.autoSpikeUseScore)), ...
            'Units','normalized', 'Position',[0.245 0.821 0.025 0.036], ...
            'BackgroundColor',bandBg, 'TooltipString','Enable the minimum Spike score filter', ...
            'Callback', @onAutoSpikeCriteriaEdit);
        uicontrol('Parent', navigatorPanel, 'Style','text', 'String','Spike score >=', ...
            'Units','normalized', 'Position',[0.275 0.827 0.105 0.026], ...
            'BackgroundColor',bandBg, 'ForegroundColor',mutedText, 'HorizontalAlignment','right');
        autoSpikeScoreEdit = uicontrol('Parent', navigatorPanel, 'Style','edit', ...
            'String', sprintf('%.2f', opts.autoSpikeScoreMin), ...
            'Units','normalized', 'Position',[0.390 0.821 0.060 0.036], ...
            'BackgroundColor','w', 'Callback', @onAutoSpikeCriteriaEdit);
        autoSpikeArtifactUseChk = uicontrol('Parent', navigatorPanel, 'Style','checkbox', 'String','', ...
            'Value', double(logical(opts.autoSpikeUseArtifact)), ...
            'Units','normalized', 'Position',[0.470 0.821 0.025 0.036], ...
            'BackgroundColor',bandBg, 'TooltipString','Enable the maximum Artifact filter', ...
            'Callback', @onAutoSpikeCriteriaEdit);
        uicontrol('Parent', navigatorPanel, 'Style','text', 'String','Artifact <=', ...
            'Units','normalized', 'Position',[0.505 0.827 0.090 0.026], ...
            'BackgroundColor',bandBg, 'ForegroundColor',mutedText, 'HorizontalAlignment','right');
        autoSpikeArtifactEdit = uicontrol('Parent', navigatorPanel, 'Style','edit', ...
            'String', sprintf('%.2f', opts.autoSpikeArtifactMax), ...
            'Units','normalized', 'Position',[0.605 0.821 0.060 0.036], ...
            'BackgroundColor','w', 'Callback', @onAutoSpikeCriteriaEdit);

        uicontrol('Parent', navigatorPanel, 'Style','text', 'String','Region', ...
            'Units','normalized', 'Position',[0.690 0.827 0.075 0.026], ...
            'BackgroundColor',bandBg, 'ForegroundColor',textColor, ...
            'HorizontalAlignment','right');
        regionDropdown = uicontrol('Parent', navigatorPanel, 'Style','popupmenu', ...
            'String',regionOptions, 'Value',regionValue, ...
            'Units','normalized', 'Position',[0.780 0.821 0.190 0.036], ...
            'BackgroundColor','w', ...
            'TooltipString','Filter the table, review navigation, and table/auto-spike EVE exports using the sensor-topography Region column', ...
            'Callback',@onRegionFilterChanged);

        uicontrol('Parent', navigatorPanel, 'Style','text', ...
            'String','Optional', ...
            'Units','normalized', 'Position',[0.040 0.783 0.120 0.024], ...
            'BackgroundColor',bandBg, 'ForegroundColor',mutedText, ...
            'HorizontalAlignment','left');
        autoSpikeProbUseChk = uicontrol('Parent', navigatorPanel, 'Style','checkbox', 'String','', ...
            'Value', double(logical(opts.autoSpikeUseProb)), ...
            'Units','normalized', 'Position',[0.170 0.781 0.025 0.030], ...
            'BackgroundColor',bandBg, 'TooltipString','Use model probability (probSpike) as an extra auto-spike filter', ...
            'Callback', @onAutoSpikeCriteriaEdit);
        uicontrol('Parent', navigatorPanel, 'Style','text', 'String','Model prob', ...
            'Units','normalized', 'Position',[0.198 0.783 0.100 0.024], ...
            'BackgroundColor',bandBg, 'ForegroundColor',textColor, 'HorizontalAlignment','left', ...
            'TooltipString','Model probability: probSpike');
        autoSpikeProbEdit = uicontrol('Parent', navigatorPanel, 'Style','edit', ...
            'String', sprintf('%.2f', opts.autoSpikeProbMin), ...
            'Units','normalized', 'Position',[0.305 0.776 0.055 0.036], ...
            'BackgroundColor','w', 'TooltipString','Minimum model probability when enabled', ...
            'Callback', @onAutoSpikeCriteriaEdit);

        autoSpikeTemplateUseChk = uicontrol('Parent', navigatorPanel, 'Style','checkbox', 'String','', ...
            'Value', double(logical(opts.autoSpikeUseTemplate)), ...
            'Units','normalized', 'Position',[0.385 0.781 0.025 0.030], ...
            'BackgroundColor',bandBg, 'TooltipString','Use template match (spikeWaveCorr) as an extra auto-spike filter', ...
            'Callback', @onAutoSpikeCriteriaEdit);
        uicontrol('Parent', navigatorPanel, 'Style','text', 'String','Template', ...
            'Units','normalized', 'Position',[0.413 0.783 0.085 0.024], ...
            'BackgroundColor',bandBg, 'ForegroundColor',textColor, 'HorizontalAlignment','left', ...
            'TooltipString','Template waveform correlation: spikeWaveCorr');
        autoSpikeTemplateEdit = uicontrol('Parent', navigatorPanel, 'Style','edit', ...
            'String', sprintf('%.2f', opts.autoSpikeTemplateMin), ...
            'Units','normalized', 'Position',[0.505 0.776 0.055 0.036], ...
            'BackgroundColor','w', 'TooltipString','Minimum template match when enabled', ...
            'Callback', @onAutoSpikeCriteriaEdit);

        autoSpikeFocalityUseChk = uicontrol('Parent', navigatorPanel, 'Style','checkbox', 'String','', ...
            'Value', double(logical(opts.autoSpikeUseFocality)), ...
            'Units','normalized', 'Position',[0.585 0.781 0.025 0.030], ...
            'BackgroundColor',bandBg, 'TooltipString','Use field focality (fieldFocalityScore) as an extra auto-spike filter', ...
            'Callback', @onAutoSpikeCriteriaEdit);
        uicontrol('Parent', navigatorPanel, 'Style','text', 'String','Focality', ...
            'Units','normalized', 'Position',[0.613 0.783 0.080 0.024], ...
            'BackgroundColor',bandBg, 'ForegroundColor',textColor, 'HorizontalAlignment','left', ...
            'TooltipString','Field focality score: fieldFocalityScore');
        autoSpikeFocalityEdit = uicontrol('Parent', navigatorPanel, 'Style','edit', ...
            'String', sprintf('%.2f', opts.autoSpikeFocalityMin), ...
            'Units','normalized', 'Position',[0.700 0.776 0.055 0.036], ...
            'BackgroundColor','w', 'TooltipString','Minimum focality score when enabled', ...
            'Callback', @onAutoSpikeCriteriaEdit);

        autoSpikeClassicUseChk = uicontrol('Parent', navigatorPanel, 'Style','checkbox', 'String','', ...
            'Value', double(logical(opts.autoSpikeUseClassic)), ...
            'Units','normalized', 'Position',[0.170 0.739 0.025 0.030], ...
            'BackgroundColor',bandBg, 'TooltipString','Use MR3-like classic transient score as an extra auto-spike filter', ...
            'Callback', @onAutoSpikeCriteriaEdit);
        uicontrol('Parent', navigatorPanel, 'Style','text', 'String','Classic shape', ...
            'Units','normalized', 'Position',[0.198 0.741 0.110 0.024], ...
            'BackgroundColor',bandBg, 'ForegroundColor',textColor, 'HorizontalAlignment','left', ...
            'TooltipString','Combined transient strength, amplitude, and sensor support score');
        autoSpikeClassicEdit = uicontrol('Parent', navigatorPanel, 'Style','edit', ...
            'String', sprintf('%.2f', opts.autoSpikeClassicMin), ...
            'Units','normalized', 'Position',[0.315 0.734 0.055 0.036], ...
            'BackgroundColor','w', 'TooltipString','Minimum classic transient score when enabled', ...
            'Callback', @onAutoSpikeCriteriaEdit);

        autoSpikeTransientUseChk = uicontrol('Parent', navigatorPanel, 'Style','checkbox', 'String','', ...
            'Value', double(logical(opts.autoSpikeUseTransient)), ...
            'Units','normalized', 'Position',[0.385 0.739 0.025 0.030], ...
            'BackgroundColor',bandBg, 'TooltipString','Use transient strength alone as an extra auto-spike filter', ...
            'Callback', @onAutoSpikeCriteriaEdit);
        uicontrol('Parent', navigatorPanel, 'Style','text', 'String','Transient z', ...
            'Units','normalized', 'Position',[0.413 0.741 0.100 0.024], ...
            'BackgroundColor',bandBg, 'ForegroundColor',textColor, 'HorizontalAlignment','left', ...
            'TooltipString','MR3-like GFP transient strength score: transientStrengthScore');
        autoSpikeTransientEdit = uicontrol('Parent', navigatorPanel, 'Style','edit', ...
            'String', sprintf('%.2f', opts.autoSpikeTransientMin), ...
            'Units','normalized', 'Position',[0.520 0.734 0.055 0.036], ...
            'BackgroundColor','w', 'TooltipString','Minimum transient strength score when enabled', ...
            'Callback', @onAutoSpikeCriteriaEdit);

        autoSpikeExtentUseChk = uicontrol('Parent', navigatorPanel, 'Style','checkbox', 'String','', ...
            'Value', double(logical(opts.autoSpikeUseExtent)), ...
            'Units','normalized', 'Position',[0.595 0.739 0.025 0.030], ...
            'BackgroundColor',bandBg, ...
            'TooltipString','Limit field extent: fraction of sensors with robust peak |Z| >= 3', ...
            'Callback', @onAutoSpikeCriteriaEdit);
        uicontrol('Parent', navigatorPanel, 'Style','text', 'String','Extent % <=', ...
            'Units','normalized', 'Position',[0.623 0.741 0.092 0.024], ...
            'BackgroundColor',bandBg, 'ForegroundColor',textColor, 'HorizontalAlignment','left', ...
            'TooltipString','Maximum percent of sensors with robust peak |Z| >= 3');
        autoSpikeExtentEdit = uicontrol('Parent', navigatorPanel, 'Style','edit', ...
            'String', sprintf('%.0f', 100 .* opts.autoSpikeExtentMax), ...
            'Units','normalized', 'Position',[0.720 0.734 0.055 0.036], ...
            'BackgroundColor','w', 'TooltipString','Maximum active-sensor extent, in percent', ...
            'Callback', @onAutoSpikeCriteriaEdit);

        autoSpikeDefaultsBtn = uicontrol('Parent', navigatorPanel, 'Style','pushbutton', ...
            'String','Defaults', 'Units','normalized', ...
            'Position',[0.790 0.734 0.085 0.036], ...
            'BackgroundColor',btnBg, ...
            'TooltipString','Use model probability of at least 0.80 as the only auto-spike filter', ...
            'Callback', @onAutoSpikeDefaults);
        autoSpikePermissiveBtn = uicontrol('Parent', navigatorPanel, 'Style','pushbutton', ...
            'String','Open', 'Units','normalized', ...
            'Position',[0.885 0.734 0.085 0.036], ...
            'BackgroundColor',[0.84 0.94 0.84], ...
            'TooltipString','Turn score filters off and show unreviewed candidates in the selected region as auto-spikes', ...
            'Callback', @onAutoSpikePermissive);

        % Make filter values easier to read and edit. Keyboard shortcuts
        % are suppressed separately while one of these boxes has focus.
        autoFilterEditHandles = {autoSpikeScoreEdit, ...
            autoSpikeArtifactEdit, autoSpikeProbEdit, ...
            autoSpikeTemplateEdit, autoSpikeFocalityEdit, ...
            autoSpikeClassicEdit, autoSpikeTransientEdit, ...
            autoSpikeExtentEdit};
        for iEdit = 1:numel(autoFilterEditHandles)
            hEdit = autoFilterEditHandles{iEdit};
            if ~isempty(hEdit) && ishandle(hEdit)
                set(hEdit, 'FontSize', 10, 'FontWeight', 'bold', ...
                    'HorizontalAlignment', 'center');
            end
        end

        navTable = uitable('Parent', navigatorPanel, ...
            'Units','normalized', ...
            'Position', opts.navigatorTablePosition, ...
            'FontSize', opts.navigatorTableFontSize, ...
            'FontName','Helvetica', ...
            'RowName', [], ...
            'CellSelectionCallback', @onNavigatorSelect);
        try, set(navTable, 'BackgroundColor', [1 1 1; 0.975 0.975 0.975]); catch, end

        uicontrol('Parent', navigatorPanel, ...
            'Style','text', ...
            'String', opts.navigatorHelpText, ...
            'Units','normalized', ...
            'Position', opts.navigatorHelpPosition, ...
            'BackgroundColor',navBg, ...
            'ForegroundColor', mutedText, ...
            'FontSize', opts.navigatorHelpFontSize, ...
            'HorizontalAlignment','left');

        installShortcutKeyHandlers();
    end

    function showNavigatorGlossary(~, ~)
        existing = findall(0, 'Type','figure', 'Tag','MEGSpikeReviewerGlossary');
        if ~isempty(existing) && ishandle(existing(1))
            figure(existing(1));
            return;
        end

        [terms, meanings] = loadNavigatorGlossary();

        % Match the window to the two-column content instead of allowing a
        % maximized or very wide terminology window with unused whitespace.
        oldRootUnits = get(groot, 'Units');
        set(groot, 'Units','pixels');
        screenPx = get(groot, 'ScreenSize');
        set(groot, 'Units',oldRootUnits);
        glossaryWidthPx = min(860, max(680, screenPx(3) - 100));
        glossaryHeightPx = min(760, max(620, screenPx(4) - 140));
        glossaryLeftPx = screenPx(1) + max(20, (screenPx(3) - glossaryWidthPx) ./ 2);
        glossaryBottomPx = screenPx(2) + max(40, (screenPx(4) - glossaryHeightPx) ./ 2);
        glossaryPositionPx = [glossaryLeftPx glossaryBottomPx ...
            glossaryWidthPx glossaryHeightPx];

        glossaryFig = figure( ...
            'Name','Candidate-table terminology (editable)', ...
            'NumberTitle','off', ...
            'Tag','MEGSpikeReviewerGlossary', ...
            'Color',[0.97 0.97 0.97], ...
            'Units','pixels', ...
            'Position',glossaryPositionPx, ...
            'CloseRequestFcn',@closeNavigatorGlossary);

        uicontrol('Parent',glossaryFig, 'Style','text', ...
            'String',['Focal and Extent use different definitions. Use the scores as review aids, ' ...
                      'not as independently validated clinical cutoffs.'], ...
            'Units','normalized', 'Position',[0.025 0.930 0.950 0.045], ...
            'BackgroundColor',[0.97 0.97 0.97], ...
            'ForegroundColor',[0.18 0.18 0.18], ...
            'FontWeight','bold', 'HorizontalAlignment','left');

        glossaryTable = uitable('Parent',glossaryFig, ...
            'Tag','MEGSpikeReviewerGlossaryTable', ...
            'Data',[terms meanings], ...
            'ColumnName',{'Term','Meaning'}, ...
            'ColumnEditable',[true true], ...
            'ColumnWidth',{115 680}, ...
            'RowName',[], ...
            'Units','normalized', ...
            'Position',[0.025 0.145 0.950 0.775], ...
            'FontSize',10, ...
            'CellSelectionCallback',@onNavigatorGlossarySelect, ...
            'CellEditCallback',@onNavigatorGlossaryEdit);

        uicontrol('Parent',glossaryFig, 'Style','text', ...
            'String',sprintf('Custom glossary file: %s', char(opts.navigatorGlossaryFile)), ...
            'Units','normalized', 'Position',[0.025 0.095 0.950 0.035], ...
            'BackgroundColor',[0.97 0.97 0.97], ...
            'ForegroundColor',[0.35 0.35 0.35], ...
            'FontSize',8, 'HorizontalAlignment','left');

        uicontrol('Parent',glossaryFig, 'Style','pushbutton', ...
            'String','Add row', 'Units','normalized', ...
            'Position',[0.025 0.030 0.120 0.050], ...
            'Callback',@addNavigatorGlossaryRow);
        uicontrol('Parent',glossaryFig, 'Style','pushbutton', ...
            'String','Remove selected', 'Units','normalized', ...
            'Position',[0.155 0.030 0.155 0.050], ...
            'Callback',@removeNavigatorGlossaryRows);
        uicontrol('Parent',glossaryFig, 'Style','pushbutton', ...
            'String','Restore built-in', 'Units','normalized', ...
            'Position',[0.625 0.030 0.165 0.050], ...
            'Callback',@restoreNavigatorGlossaryDefaults);
        glossaryStatusText = uicontrol('Parent',glossaryFig, 'Style','text', ...
            'String','No unsaved terminology changes.', ...
            'Units','normalized', 'Position',[0.325 0.035 0.285 0.038], ...
            'BackgroundColor',[0.97 0.97 0.97], ...
            'ForegroundColor',[0.25 0.45 0.25], ...
            'FontSize',9, 'HorizontalAlignment','left');

        uicontrol('Parent',glossaryFig, 'Style','pushbutton', ...
            'String','Save terms', 'Units','normalized', ...
            'Position',[0.805 0.030 0.170 0.050], ...
            'BackgroundColor',[0.84 0.94 0.84], ...
            'Callback',@saveNavigatorGlossary);

        setappdata(glossaryFig, 'GlossaryTable', glossaryTable);
        setappdata(glossaryFig, 'GlossaryStatusText', glossaryStatusText);
        setappdata(glossaryFig, 'SelectedGlossaryRows', []);
        setappdata(glossaryFig, 'GlossaryDirty', false);
    end

    function [terms, meanings] = defaultNavigatorGlossary()
        terms = { ...
            'Event'; 'Time'; 'Model'; 'GFP'; 'Snap ms'; 'Model p'; ...
            'Spike'; 'Artifact'; 'Classic'; 'Transient'; 'Amp'; 'Ch'; ...
            'Template'; 'Pattern'; 'Region'; 'Focal'; 'Extent %'; 'Nact'; ...
            'Outlier'; 'Flags'; 'Auto label'; 'Dup'; 'Review'};

        meanings = { ...
            'Candidate event number in the current file.'; ...
            'Active/export time: candidate, GFP peak, or spike onset according to the Timing selector.'; ...
            'Original model-candidate time before optional GFP/onset correction.'; ...
            'Time of the selected global-field-power peak.'; ...
            'GFP time minus model time, in milliseconds.'; ...
            'CNN/model probability that the event is a spike.'; ...
            'Composite spike-likeness score from sharpness and spatial/regional structure.'; ...
            'Composite artifact score including single-sensor, ECG, and EOG evidence.'; ...
            'Classic transient score combining transient strength, amplitude, and sensor support.'; ...
            'Normalized GFP transient-strength score derived from robust transient Z.'; ...
            'Normalized peak-to-peak amplitude score.'; ...
            'Number of sensors supporting the transient.'; ...
            'Correlation with the reviewed spike-wave template.'; ...
            'Template-based suggestion such as spike-like, uncertain, or weak match.'; ...
            'Dominant signed sensor-topography region.'; ...
            ['Legacy half-maximum focality. Sensors >=50% of the strongest sensor are active. ' ...
             'Score=1 for 2-15% active, declines to 0 at 35%, and is 0 below 2% or above 35%.']; ...
            'Percent of sensors whose peak amplitude reaches robust per-sensor baseline |Z| >= 3.'; ...
            'Number of sensors counted in Extent %.'; ...
            'Number of atypical-feature flags among events currently labeled auto-spike.'; ...
            'Compact reviewer warnings derived from waveform and artifact metrics.'; ...
            'Current automatic or human-preserved category for the event.'; ...
            'Duplicate status after optional active-time merging within the current filtered list.'; ...
            'Expert label: 1=spike, 0=no-spike, blank=not reviewed.'};
    end

    function [terms, meanings] = loadNavigatorGlossary()
        [terms, meanings] = defaultNavigatorGlossary();
        glossaryFile = char(opts.navigatorGlossaryFile);
        if exist(glossaryFile, 'file') ~= 2
            return;
        end
        try
            G = readtable(glossaryFile, 'TextType','string');
            if ~all(ismember({'Term','Meaning'}, G.Properties.VariableNames))
                warning('Custom terminology file lacks Term/Meaning columns. Using built-in glossary.');
                return;
            end
            customTerms = cellstr(strtrim(string(G.Term)));
            customMeanings = cellstr(strtrim(string(G.Meaning)));
            keep = ~cellfun(@isempty, customTerms);
            if any(keep)
                terms = customTerms(keep);
                meanings = customMeanings(keep);
            end
        catch ME
            warning('Could not load custom terminology glossary: %s', ME.message);
        end
    end

    function onNavigatorGlossarySelect(src, event)
        glossaryFig = ancestor(src, 'figure');
        rows = [];
        try
            if ~isempty(event.Indices)
                rows = unique(event.Indices(:,1));
            end
        catch
        end
        setappdata(glossaryFig, 'SelectedGlossaryRows', rows);
    end

    function onNavigatorGlossaryEdit(src, ~)
        glossaryFig = ancestor(src, 'figure');
        markNavigatorGlossaryDirty(glossaryFig);
    end

    function markNavigatorGlossaryDirty(glossaryFig)
        if isempty(glossaryFig) || ~ishandle(glossaryFig)
            return;
        end
        setappdata(glossaryFig, 'GlossaryDirty', true);
        statusText = getappdata(glossaryFig, 'GlossaryStatusText');
        if ~isempty(statusText) && ishandle(statusText)
            set(statusText, 'String','Unsaved terminology changes.', ...
                'ForegroundColor',[0.75 0.25 0.10]);
        end
        set(glossaryFig, 'Name','Candidate-table terminology (unsaved)');
    end

    function addNavigatorGlossaryRow(src, ~)
        glossaryFig = ancestor(src, 'figure');
        glossaryTable = getappdata(glossaryFig, 'GlossaryTable');
        D = get(glossaryTable, 'Data');
        D(end+1,1:2) = {'New term','Add definition here.'};
        set(glossaryTable, 'Data', D);
        setappdata(glossaryFig, 'SelectedGlossaryRows', size(D,1));
        markNavigatorGlossaryDirty(glossaryFig);
    end

    function removeNavigatorGlossaryRows(src, ~)
        glossaryFig = ancestor(src, 'figure');
        glossaryTable = getappdata(glossaryFig, 'GlossaryTable');
        rows = getappdata(glossaryFig, 'SelectedGlossaryRows');
        if isempty(rows)
            warning('Select one or more glossary rows before removing.');
            return;
        end
        D = get(glossaryTable, 'Data');
        rows = rows(rows >= 1 & rows <= size(D,1));
        D(rows,:) = [];
        set(glossaryTable, 'Data', D);
        setappdata(glossaryFig, 'SelectedGlossaryRows', []);
        markNavigatorGlossaryDirty(glossaryFig);
    end

    function restoreNavigatorGlossaryDefaults(src, ~)
        glossaryFig = ancestor(src, 'figure');
        glossaryTable = getappdata(glossaryFig, 'GlossaryTable');
        [terms, meanings] = defaultNavigatorGlossary();
        set(glossaryTable, 'Data', [terms meanings]);
        setappdata(glossaryFig, 'SelectedGlossaryRows', []);
        markNavigatorGlossaryDirty(glossaryFig);
        fprintf('Restored built-in terminology in the editor. Click Save terms to persist it.\n');
    end

    function saveNavigatorGlossary(src, ~)
        glossaryFig = ancestor(src, 'figure');
        saveNavigatorGlossaryFigure(glossaryFig, true);
    end

    function closeNavigatorGlossary(src, ~)
        glossaryFig = src;
        dirtyValue = getappdata(glossaryFig, 'GlossaryDirty');
        dirty = ~isempty(dirtyValue) && logical(dirtyValue);
        if ~dirty || saveNavigatorGlossaryFigure(glossaryFig, true)
            delete(glossaryFig);
        end
    end

    function saveOpenNavigatorGlossaryIfNeeded()
        glossaryFigs = findall(0, 'Type','figure', 'Tag','MEGSpikeReviewerGlossary');
        for iGlossary = 1:numel(glossaryFigs)
            if ~ishandle(glossaryFigs(iGlossary))
                continue;
            end
            dirtyValue = getappdata(glossaryFigs(iGlossary), 'GlossaryDirty');
            if ~isempty(dirtyValue) && logical(dirtyValue)
                saveNavigatorGlossaryFigure(glossaryFigs(iGlossary), true);
            end
        end
    end

    function ok = saveNavigatorGlossaryFigure(glossaryFig, showError)
        ok = false;
        if nargin < 2
            showError = true;
        end
        if isempty(glossaryFig) || ~ishandle(glossaryFig)
            ok = true;
            return;
        end

        glossaryTable = getappdata(glossaryFig, 'GlossaryTable');
        if isempty(glossaryTable) || ~ishandle(glossaryTable)
            ok = true;
            return;
        end

        % Older MATLAB releases may leave the last edited cell uncommitted
        % until focus changes. Temporarily disabling the table commits it.
        try
            set(glossaryTable, 'Enable','off');
            drawnow;
            set(glossaryTable, 'Enable','on');
            drawnow;
        catch
        end

        D = get(glossaryTable, 'Data');
        if isempty(D)
            warning('Glossary is empty; nothing was saved.');
            return;
        end

        termText = strtrim(string(D(:,1)));
        meaningText = strtrim(string(D(:,2)));
        keep = strlength(termText) > 0;
        termText = termText(keep);
        meaningText = meaningText(keep);
        G = table(termText, meaningText, 'VariableNames', {'Term','Meaning'});

        glossaryFile = char(opts.navigatorGlossaryFile);
        glossaryDir = fileparts(glossaryFile);
        try
            if ~isempty(glossaryDir) && exist(glossaryDir, 'dir') ~= 7
                mkdir(glossaryDir);
            end
            writetable(G, glossaryFile);
            set(glossaryTable, 'Data', [cellstr(termText) cellstr(meaningText)]);
            setappdata(glossaryFig, 'GlossaryDirty', false);
            statusText = getappdata(glossaryFig, 'GlossaryStatusText');
            if ~isempty(statusText) && ishandle(statusText)
                set(statusText, 'String','Terminology saved.', ...
                    'ForegroundColor',[0.20 0.50 0.20]);
            end
            set(glossaryFig, 'Name','Candidate-table terminology (saved)');
            fprintf('Saved terminology glossary:\n%s\n', glossaryFile);
            ok = true;
        catch ME
            if showError
                errordlg(sprintf('Could not save terminology glossary:\n%s\n\nTarget:\n%s', ...
                    ME.message, glossaryFile), 'Glossary save error');
            else
                warning('Could not save terminology glossary: %s', ME.message);
            end
        end
    end

    function onAutoFbFilterChanged(src, ~)
        optsList = get(src, 'String');
        if ischar(optsList)
            optsList = cellstr(optsList);
        end
        val = get(src, 'Value');
        if isempty(val) || val < 1 || val > numel(optsList)
            val = 1;
        end
        state.navigatorAutoFbFilter = optsList{val};
        updateReviewNavigator();
        if ~strcmpi(opts.navigatorRegionFilter, 'All regions')
            if ~isempty(state.navigatorListedIdx) && ~ismember(state.i, state.navigatorListedIdx)
                state.i = state.navigatorListedIdx(1);
            end
            resetInspection();
            plotCurrent();
        end
    end

    function onRegionFilterChanged(src, ~)
        if is_export_busy()
            set(src, 'Value', find(strcmpi(regionOptions, opts.navigatorRegionFilter), 1));
            return;
        end
        regionValue = round(get(src, 'Value'));
        opts.navigatorRegionFilter = regionOptions{regionValue};
        state.duplicateStateDirty = true;
        state.navigatorMergeScopeIdx = [];
        updateReviewNavigator();
        if ~isempty(state.navigatorListedIdx) && ~ismember(state.i, state.navigatorListedIdx)
            state.i = state.navigatorListedIdx(1);
        end
        resetInspection();
        plotCurrent();
        set_export_buttons_busy(false);
        drawnow;
    end

    function idx = apply_region_filter(idx)
        regions = get_string_col(Tfull, {'topoRegion','Topo'}, ...
            repmat(string('unknown'), height(Tfull), 1));
        idx = filter_region_rows(idx, regions, opts.navigatorRegionFilter);
    end

    function label = region_export_label(label)
        if ~strcmpi(opts.navigatorRegionFilter, 'All regions')
            label = [char(label) '_region_' lower(opts.navigatorRegionFilter)];
        end
    end

    function label = auto_spike_export_label()
        label = 'Export all auto-spike EVE';
        if ~strcmpi(opts.navigatorRegionFilter, 'All regions')
            label = sprintf('Export %s auto-spike EVE', lower(opts.navigatorRegionFilter));
        end
    end

    function updateReviewNavigator()
        if isempty(navTable) || ~ishandle(navTable)
            return;
        end

        ownProgress = ~is_ui_progress_active();
        if ownProgress
            start_ui_progress('Updating candidate table...', 0.04);
        else
            update_ui_progress(0.08, 'Updating candidate table...');
        end

        try
            N = height(Tfull);
            ensure_all_candidate_times();
            idxListed = apply_navigator_filter((1:N)', state.navigatorAutoFbFilter);
            state.navigatorListedIdx = idxListed(:);
            update_ui_progress(0.15, sprintf('Filtered table to %d event(s)...', numel(idxListed)));

            Dall = make_navigator_display_data(idxListed);
            allColumnNames = navigator_column_names();
            visibleIdx = navigator_visible_column_indices();
            D = Dall(:, visibleIdx);
            visibleNames = allColumnNames(visibleIdx);
            update_ui_progress(0.88, 'Applying table changes...');
            set(navTable, 'Data', D);
            set(navTable, 'ColumnName', visibleNames);
            set(navTable, 'ColumnEditable', false(1,numel(visibleIdx)));
            set_auto_spike_criteria_edits();
            try
                set(navTable, 'ColumnWidth', opts.navigatorColumnWidth(visibleIdx));
            catch
            end
            set(navTable, 'CellSelectionCallback', @onNavigatorSelect);

            if ~isempty(regionDropdown) && ishandle(regionDropdown)
                set(regionDropdown, 'Value', find(strcmpi(regionOptions, opts.navigatorRegionFilter), 1));
            end

            if ~isempty(autoFbDropdown) && ishandle(autoFbDropdown)
                optsList = get(autoFbDropdown, 'String');
                if ischar(optsList), optsList = cellstr(optsList); end
                hit = find(strcmpi(optsList, state.navigatorAutoFbFilter), 1, 'first');
                if ~isempty(hit)
                    set(autoFbDropdown, 'Value', hit);
                end
            end

            update_ui_progress(0.95, 'Refreshing navigation display...');
            updateProbabilityNavigator();
            installShortcutKeyHandlers();
            if ownProgress
                finish_ui_progress(sprintf('Table updated: %d event(s) visible | %s.', ...
                    numel(idxListed), opts.navigatorRegionFilter));
            end
        catch ME
            if ownProgress
                fail_ui_progress('Candidate table update failed.');
            end
            rethrow(ME);
        end
    end

    function names = navigator_column_names()
        names = {'Event','Time','Model','GFP','Snap ms','Model p', ...
            'Spike','Artifact','Classic','Transient','Amp','Ch', ...
            'Template','Pattern','Region','Focal','Extent %','Nact', ...
            'Outlier','Flags','Auto label','Dup','Review'};
    end

    function visibleIdx = navigator_visible_column_indices()
        allNames = navigator_column_names();
        requested = cellstr(string(opts.navigatorVisibleColumns));
        visibleIdx = find(ismember(allNames, requested));
        if isempty(visibleIdx)
            visibleIdx = 1:numel(allNames);
            opts.navigatorVisibleColumns = allNames;
        end
    end

    function chooseNavigatorColumns(~, ~)
        allNames = navigator_column_names();
        initialIdx = navigator_visible_column_indices();
        [selectedIdx, ok] = listdlg( ...
            'ListString',allNames, ...
            'SelectionMode','multiple', ...
            'InitialValue',initialIdx, ...
            'ListSize',[280 430], ...
            'Name','Visible candidate-table columns', ...
            'PromptString',{'Select metrics to display.', ...
                            'Use Ctrl-click or Shift-click for multiple columns.'});
        if ~ok
            return;
        end
        if isempty(selectedIdx)
            warning('At least one candidate-table column must remain visible.');
            return;
        end

        opts.navigatorVisibleColumns = allNames(selectedIdx);
        visibleColumns = opts.navigatorVisibleColumns; %#ok<NASGU>
        preferenceFile = char(opts.navigatorVisibleColumnsFile);
        preferenceDir = fileparts(preferenceFile);
        try
            if ~isempty(preferenceDir) && exist(preferenceDir, 'dir') ~= 7
                mkdir(preferenceDir);
            end
            save(preferenceFile, 'visibleColumns');
            fprintf('Saved visible table columns:\n%s\n', preferenceFile);
        catch ME
            warning('Could not save table-column preferences: %s', ME.message);
        end
        updateReviewNavigator();
    end

    function idxOut = apply_navigator_filter(idxIn, filterName)
        idxOut = apply_region_filter(idxIn);
        state.navigatorMergeScopeIdx = idxOut;
        if isempty(idxOut)
            return;
        end
        filterName = lower(strtrim(char(string(filterName))));
        if ~(isempty(filterName) || strcmp(filterName, 'all'))
            autoFb = get_string_col(Tfull, {'pseudoLabel','AutoFB','autoFB','automaticFeedback'}, repmat(string('review'), height(Tfull), 1));
            reviewLabel = Tfull.reviewLabel;

            switch filterName
                case 'auto-spike outliers'
                    isOut = false(height(Tfull),1);
                    if ismember('isAutoSpikeOutlier', Tfull.Properties.VariableNames)
                        isOut = logical(Tfull.isAutoSpikeOutlier);
                    elseif ismember('autoSpikeOutlierScore', Tfull.Properties.VariableNames)
                        isOut = Tfull.autoSpikeOutlierScore >= 2;
                    end
                    idxOut = idxOut(strcmpi(cellstr(autoFb(idxOut)), 'auto-spike') & isOut(idxOut));
                case 'human-spike'
                    idxOut = idxOut(reviewLabel(idxOut) == 1);
                case 'human-no-spike'
                    idxOut = idxOut(reviewLabel(idxOut) == 0);
                otherwise
                    idxOut = idxOut(strcmpi(cellstr(autoFb(idxOut)), filterName));
            end
        end

        state.navigatorMergeScopeIdx = idxOut(:);
        if isfield(state, 'mergeDuplicateTimepoints') && state.mergeDuplicateTimepoints && ~isempty(idxOut)
            update_duplicate_state(false, idxOut);
            if ~isfield(state, 'showMergedDuplicates') || ~state.showMergedDuplicates
                keepMask = true(height(Tfull),1);
                if ismember('gfpDuplicateKeep', Tfull.Properties.VariableNames)
                    keepMask = logical(Tfull.gfpDuplicateKeep);
                end
                idxOut = idxOut(keepMask(idxOut));
            end
        end
    end

    function D = make_navigator_display_data(idxListed)
        n = numel(idxListed);
        D = cell(n, 23);
        activeTimes = get_cached_export_display_time_sec(idxListed);
        modelTimes = get_model_display_time_sec(idxListed);
        gfpTimes = get_cached_gfp_display_time_sec(idxListed);
        snapOffsets = get_cached_gfp_snap_offset_ms(idxListed);
        prob = get_numeric_col(Tfull, {'probSpike','Prob'}, nan(height(Tfull),1));
        spk = get_numeric_col(Tfull, {'spikeScore','Spk'}, nan(height(Tfull),1));
        art = get_numeric_col(Tfull, {'artifactScore','Art'}, nan(height(Tfull),1));
        classicScore = get_numeric_col(Tfull, {'classicTransientScore','Classic'}, nan(height(Tfull),1));
        transientScore = get_numeric_col(Tfull, {'transientStrengthScore','Transient'}, nan(height(Tfull),1));
        ampScore = get_numeric_col(Tfull, {'peakToPeakAmpScore','Amp'}, nan(height(Tfull),1));
        supportCount = get_numeric_col(Tfull, {'sensorSupportCount','Chan'}, nan(height(Tfull),1));
        tpl = get_numeric_col(Tfull, {'spikeWaveCorr','Tpl'}, nan(height(Tfull),1));
        tplSug = get_string_col(Tfull, {'templateSuggestion','TplSug'}, strings(height(Tfull),1));
        topo = get_string_col(Tfull, {'topoRegion','Topo'}, strings(height(Tfull),1));
        foc = get_numeric_col(Tfull, {'fieldFocalityScore','Foc'}, nan(height(Tfull),1));
        extentFrac = get_numeric_col(Tfull, {'fieldExtentFrac','Extent'}, nan(height(Tfull),1));
        activeCount = get_numeric_col(Tfull, {'fieldActiveSensorCount','Nact'}, nan(height(Tfull),1));
        out = get_numeric_col(Tfull, {'autoSpikeOutlierScore','Out'}, nan(height(Tfull),1));
        aid = get_numeric_col(Tfull, {'reviewAidScore','Aid'}, nan(height(Tfull),1));
        flags = get_string_col(Tfull, {'reviewFlags','Flags'}, strings(height(Tfull),1));
        autoFb = get_string_col(Tfull, {'pseudoLabel','AutoFB','autoFB','automaticFeedback'}, repmat(string('review'), height(Tfull),1));

        update_ui_progress(0.30, 'Formatting cached candidate data...');
        progressEvery = max(1, ceil(max(1, n) ./ 20));

        for rr = 1:n
            ii = idxListed(rr);
            D{rr,1} = ii;
            D{rr,2} = format_nav_number(activeTimes(rr), 3);
            D{rr,3} = format_nav_number(modelTimes(rr), 3);
            D{rr,4} = format_nav_number(gfpTimes(rr), 3);
            D{rr,5} = format_nav_number(snapOffsets(rr), 0);
            D{rr,6} = format_nav_number(prob(ii), 2);
            D{rr,7} = format_nav_number(spk(ii), 2);
            D{rr,8} = format_nav_number(art(ii), 2);
            D{rr,9} = format_nav_number(classicScore(ii), 2);
            D{rr,10} = format_nav_number(transientScore(ii), 2);
            D{rr,11} = format_nav_number(ampScore(ii), 2);
            D{rr,12} = format_nav_number(supportCount(ii), 0);
            D{rr,13} = format_nav_number(tpl(ii), 2);
            D{rr,14} = char(tplSug(ii));
            D{rr,15} = char(topo(ii));
            D{rr,16} = format_nav_number(foc(ii), 2);
            D{rr,17} = format_nav_number(100*extentFrac(ii), 1);
            D{rr,18} = format_nav_number(activeCount(ii), 0);
            D{rr,19} = format_nav_number(out(ii), 1);
            D{rr,20} = char(flags(ii));
            D{rr,21} = char(autoFb(ii));
            D{rr,22} = duplicate_status_text(ii);
            D{rr,23} = label_to_text(Tfull.reviewLabel(ii));
            if ii == state.i
                D{rr,23} = [D{rr,23} '  <-- Current'];
            end
            if mod(rr, progressEvery) == 0 || rr == n
                update_ui_progress(0.60 + 0.25 .* (rr ./ max(1, n)), ...
                    sprintf('Formatting table row %d of %d...', rr, n));
            end
        end
    end

    function onNavigatorSelect(~, event)
        indices = [];
        try
            indices = event.Indices;
        catch
            if isstruct(event) && isfield(event, 'Indices')
                indices = event.Indices;
            end
        end
        if isempty(indices)
            return;
        end

        row = indices(1,1);
        if ~isfield(state, 'navigatorListedIdx') || isempty(state.navigatorListedIdx)
            updateReviewNavigator();
        end
        if ~isfield(state, 'navigatorListedIdx') || isempty(state.navigatorListedIdx)
            return;
        end
        if row < 1 || row > numel(state.navigatorListedIdx)
            return;
        end

        state.i = state.navigatorListedIdx(row);
        resetInspection();
        plotCurrent();
        updateReviewNavigator();
        drawnow;
    end

    function exportTableNavigatorEve(~, ~)
        if is_export_busy(), return; end
        set_export_buttons_busy(true, 'Exporting table...');
        cleanupExportButtons = onCleanup(@() set_export_buttons_busy(false)); %#ok<NASGU>
        start_ui_progress('Preparing visible-table export...', 0.04);
        cleanupExportProgress = onCleanup(@() stop_ui_progress_if_active( ...
            'Table EVE export stopped before completion.')); %#ok<NASGU>
        update_ui_progress(0.10, 'Collecting visible table events...');
        if ~isfield(state, 'navigatorListedIdx') || isempty(state.navigatorListedIdx)
            updateReviewNavigator();
        end
        if ~isfield(state, 'navigatorListedIdx') || isempty(state.navigatorListedIdx)
            fprintf('No visible table events to export.\n');
            fail_ui_progress('No visible table events to export.');
            return;
        end
        idxListed = state.navigatorListedIdx(:);
        if isfield(state, 'mergeDuplicateTimepoints') && state.mergeDuplicateTimepoints && ...
                isfield(state, 'navigatorMergeScopeIdx')
            idxScope = normalize_duplicate_scope(state.navigatorMergeScopeIdx);
            update_duplicate_state(false, idxScope);
            keepMask = logical(Tfull.gfpDuplicateKeep);
            idxListed = idxScope(keepMask(idxScope));
        end
        Tlisted = Tfull(idxListed,:);
        update_ui_progress(0.38, sprintf('Preparing timing for %d event(s)...', numel(idxListed)));
        update_active_timing_columns(idxListed);
        eventListed = get_export_event_samples(idxListed);
        filterLabel = regexprep(lower(char(string(state.navigatorAutoFbFilter))), '[^a-z0-9]+', '_');
        listLabel = ['table_' filterLabel];
        listedCode = opts.listedEventCode;
        % If the visible list itself is auto-spike, export those rows as spike events.
        forceListedAsSpike = strcmpi(strtrim(char(string(state.navigatorAutoFbFilter))), 'auto-spike');
        if forceListedAsSpike
            listedCode = opts.reviewedSpikeCode;
            listLabel = 'table_auto_spike_1111';
            if ismember('reviewLabel', Tlisted.Properties.VariableNames)
                try
                    Tlisted.reviewLabel(:) = NaN;
                catch
                    Tlisted.reviewLabel = nan(height(Tlisted),1);
                end
            end
        end
        listLabel = region_export_label(listLabel);
        try
            update_ui_progress(0.82, 'Writing table EVE file...');
            listedFile = export_listed_eve_file(Tlisted, eventListed, rawFile, FsReview, ...
                opts.reviewedSpikeCode, opts.reviewedNoSpikeCode, listedCode, outMat, listLabel);
            fprintf('Exported table EVE (%d visible events, code=%d):\n%s\n', ...
                numel(idxListed), listedCode, listedFile);
            finish_ui_progress(sprintf('Table EVE exported: %d event(s).', numel(idxListed)));
        catch ME
            fail_ui_progress('Table EVE export failed.');
            warning('Could not export table EVE.\n%s', ME.message);
        end
    end
    function exportAutoSpikeEve(~, ~)
        if is_export_busy(), return; end
        set_export_buttons_busy(true, 'Exporting auto...');
        cleanupExportButtons = onCleanup(@() set_export_buttons_busy(false)); %#ok<NASGU>
        start_ui_progress('Preparing auto-spike export...', 0.04);
        cleanupExportProgress = onCleanup(@() stop_ui_progress_if_active( ...
            'Auto-spike EVE export stopped before completion.')); %#ok<NASGU>
        autoFb = strings(height(Tfull),1);
        autoNames = {'pseudoLabel','AutoFB','autoFB','automaticFeedback'};
        foundAuto = false;
        update_ui_progress(0.12, 'Finding auto-spike events...');
        for kkAuto = 1:numel(autoNames)
            nmAuto = autoNames{kkAuto};
            if ismember(nmAuto, Tfull.Properties.VariableNames)
                autoFb = string(Tfull.(nmAuto));
                autoFb = autoFb(:);
                foundAuto = true;
                break;
            end
        end
        if ~foundAuto
            fail_ui_progress('Auto-spike EVE export failed: label column missing.');
            warning('No pseudoLabel/AutoFB column found; cannot export auto-spike EVE.');
            return;
        end
        if numel(autoFb) < height(Tfull)
            autoFb(end+1:height(Tfull),1) = "";
        elseif numel(autoFb) > height(Tfull)
            autoFb = autoFb(1:height(Tfull));
        end
        idxAuto = find(strcmpi(strtrim(autoFb), 'auto-spike'));
        idxAuto = apply_region_filter(idxAuto);
        idxAutoAll = idxAuto;
        update_ui_progress(0.28, sprintf('Found %d auto-spike event(s)...', numel(idxAutoAll)));
        if isfield(state, 'mergeDuplicateTimepoints') && state.mergeDuplicateTimepoints
            [autoKeep, ~, ~, ~] = compute_duplicate_state_for_rows(idxAuto);
            idxAuto = idxAuto(autoKeep(idxAuto));
        end
        if isempty(idxAuto)
            fprintf('No auto-spike events to export.\n');
            fail_ui_progress('No auto-spike events to export.');
            return;
        end
        Tauto = Tfull(idxAuto,:);
        update_ui_progress(0.58, sprintf('Preparing timing for %d event(s)...', numel(idxAuto)));
        update_active_timing_columns(idxAuto);
        eventAuto = get_export_event_samples(idxAuto);
        % Auto-spike EVE means the automatic spike set, independent of manual review state.
        if ismember('reviewLabel', Tauto.Properties.VariableNames)
            try
                Tauto.reviewLabel(:) = NaN;
            catch
                Tauto.reviewLabel = nan(height(Tauto),1);
            end
        end
        try
            update_ui_progress(0.82, 'Writing auto-spike EVE file...');
            autoFile = export_listed_eve_file(Tauto, eventAuto, rawFile, FsReview, ...
                opts.reviewedSpikeCode, opts.reviewedNoSpikeCode, opts.reviewedSpikeCode, ...
                outMat, region_export_label('all_auto_spike_1111'));
            fprintf('Exported auto-spike EVE (%s, %d/%d events after merge, all code=%d):\n%s\n', ...
                opts.navigatorRegionFilter, numel(idxAuto), numel(idxAutoAll), opts.reviewedSpikeCode, autoFile);
            finish_ui_progress(sprintf('Auto-spike EVE exported: %d event(s).', numel(idxAuto)));
        catch ME
            fail_ui_progress('Auto-spike EVE export failed.');
            warning('Could not export auto-spike EVE.\n%s', ME.message);
        end
    end
    function tf = is_export_busy()
        tf = isfield(state, 'exportBusy') && state.exportBusy;
    end

    function set_export_buttons_busy(tf, activeLabel)
        if nargin < 2 || isempty(activeLabel)
            activeLabel = 'Exporting...';
        end
        state.exportBusy = logical(tf);
        if state.exportBusy
            tableLabel = activeLabel;
            autoLabel = 'Exporting...';
            enableState = 'off';
        else
            tableLabel = 'Export table EVE';
            autoLabel = auto_spike_export_label();
            enableState = 'on';
        end
        try
            if exist('exportTableEveBtn','var') && ishandle(exportTableEveBtn)
                set(exportTableEveBtn, 'Enable', enableState, 'String', tableLabel);
            end
            if exist('exportAllAutoEveBtn','var') && ishandle(exportAllAutoEveBtn)
                set(exportAllAutoEveBtn, 'Enable', enableState, 'String', autoLabel);
            end
            if exist('exportReviewedEveBtn','var') && ishandle(exportReviewedEveBtn)
                set(exportReviewedEveBtn, 'Enable', enableState);
            end
            drawnow;
        catch
        end
    end

    function tf = is_ui_progress_active()
        tf = isfield(state, 'uiProgressActive') && logical(state.uiProgressActive);
    end

    function start_ui_progress(message, fraction)
        if nargin < 2 || isempty(fraction)
            fraction = 0.02;
        end
        state.uiProgressActive = true;
        state.uiProgressFraction = 0;
        render_ui_progress(fraction, message, [0.00 0.45 0.74], true);
    end

    function update_ui_progress(fraction, message)
        if ~is_ui_progress_active()
            return;
        end
        render_ui_progress(fraction, message, [0.00 0.45 0.74], true);
    end

    function finish_ui_progress(message)
        state.uiProgressActive = false;
        render_ui_progress(1, message, [0.20 0.62 0.32], false);
    end

    function fail_ui_progress(message)
        state.uiProgressActive = false;
        render_ui_progress(1, message, [0.78 0.24 0.20], false);
    end

    function stop_ui_progress_if_active(message)
        if is_ui_progress_active()
            fail_ui_progress(message);
        end
    end

    function render_ui_progress(fraction, message, barColor, showPercent)
        fraction = max(0, min(1, double(fraction)));
        if showPercent && isfield(state, 'uiProgressFraction')
            fraction = max(fraction, double(state.uiProgressFraction));
        end
        state.uiProgressFraction = fraction;
        try
            if ~isempty(navProgressTrack) && ishandle(navProgressTrack)
                set(navProgressTrack, 'Visible','on');
            end
            if ~isempty(navProgressFill) && ishandle(navProgressFill)
                set(navProgressFill, ...
                    'Position',[0 0 max(0.002, fraction) 1], ...
                    'BackgroundColor',barColor);
            end
            if ~isempty(navProgressText) && ishandle(navProgressText)
                if showPercent
                    statusMessage = sprintf('%s  (%d%%)', message, round(100 .* fraction));
                else
                    statusMessage = message;
                end
                set(navProgressText, 'String',statusMessage, ...
                    'ForegroundColor',[0.18 0.18 0.18]);
            end
            if state.tableTimingBusy
                drawnow limitrate nocallbacks;
            else
                drawnow;
            end
        catch
            % Progress feedback must never interrupt the review operation.
        end
    end

    function x = get_numeric_col(T, names, defaultVal)
        x = defaultVal;
        for kk = 1:numel(names)
            if ismember(names{kk}, T.Properties.VariableNames)
                x = T.(names{kk});
                if iscell(x), x = str2double(string(x)); end
                x = double(x(:));
                return;
            end
        end
    end

    function s = get_string_col(T, names, defaultVal)
        s = string(defaultVal);
        for kk = 1:numel(names)
            if ismember(names{kk}, T.Properties.VariableNames)
                s = string(T.(names{kk}));
                s = s(:);
                return;
            end
        end
    end
    function onAutoSpikeCriteriaEdit(~, ~)
        opts.autoSpikeUseProb = read_checkbox_value(autoSpikeProbUseChk, opts.autoSpikeUseProb);
        opts.autoSpikeProbMin = read_unit_interval_edit(autoSpikeProbEdit, opts.autoSpikeProbMin);
        opts.autoSpikeUseScore = read_checkbox_value(autoSpikeScoreUseChk, opts.autoSpikeUseScore);
        opts.autoSpikeScoreMin = read_unit_interval_edit(autoSpikeScoreEdit, opts.autoSpikeScoreMin);
        opts.autoSpikeUseArtifact = read_checkbox_value(autoSpikeArtifactUseChk, opts.autoSpikeUseArtifact);
        opts.autoSpikeArtifactMax = read_unit_interval_edit(autoSpikeArtifactEdit, opts.autoSpikeArtifactMax);
        opts.autoSpikeUseTemplate = read_checkbox_value(autoSpikeTemplateUseChk, opts.autoSpikeUseTemplate);
        opts.autoSpikeTemplateMin = read_unit_interval_edit(autoSpikeTemplateEdit, opts.autoSpikeTemplateMin);
        opts.autoSpikeUseFocality = read_checkbox_value(autoSpikeFocalityUseChk, opts.autoSpikeUseFocality);
        opts.autoSpikeFocalityMin = read_unit_interval_edit(autoSpikeFocalityEdit, opts.autoSpikeFocalityMin);
        opts.autoSpikeUseClassic = read_checkbox_value(autoSpikeClassicUseChk, opts.autoSpikeUseClassic);
        opts.autoSpikeClassicMin = read_unit_interval_edit(autoSpikeClassicEdit, opts.autoSpikeClassicMin);
        opts.autoSpikeUseTransient = read_checkbox_value(autoSpikeTransientUseChk, opts.autoSpikeUseTransient);
        opts.autoSpikeTransientMin = read_unit_interval_edit(autoSpikeTransientEdit, opts.autoSpikeTransientMin);
        opts.autoSpikeUseExtent = read_checkbox_value(autoSpikeExtentUseChk, opts.autoSpikeUseExtent);
        opts.autoSpikeExtentMax = read_percent_edit(autoSpikeExtentEdit, opts.autoSpikeExtentMax);
        opts.autoSpikeUseAid = read_checkbox_value(autoSpikeAidUseChk, opts.autoSpikeUseAid);
        opts.autoSpikeAidMin = read_unit_interval_edit(autoSpikeAidEdit, opts.autoSpikeAidMin);
        set_auto_spike_criteria_edits();
        recompute_auto_feedback_labels(true);
    end

    function onAutoSpikeDefaults(~, ~)
        opts.autoSpikeUseScore = false;
        opts.autoSpikeScoreMin = 0.70;
        opts.autoSpikeUseArtifact = false;
        opts.autoSpikeArtifactMax = 0.30;
        opts.autoSpikeUseProb = true;
        opts.autoSpikeProbMin = 0.80;
        opts.autoSpikeUseTemplate = false;
        opts.autoSpikeTemplateMin = 0.60;
        opts.autoSpikeUseFocality = false;
        opts.autoSpikeFocalityMin = 0.40;
        opts.autoSpikeUseClassic = false;
        opts.autoSpikeClassicMin = 0.60;
        opts.autoSpikeUseTransient = false;
        opts.autoSpikeTransientMin = 0.60;
        opts.autoSpikeUseExtent = false;
        opts.autoSpikeExtentMax = 0.35;
        opts.autoSpikeUseAid = false;
        opts.autoSpikeAidMin = 0.70;
        set_auto_spike_criteria_edits();
        recompute_auto_feedback_labels(true);
    end

    function onAutoSpikePermissive(~, ~)
        opts.autoSpikeUseScore = false;
        opts.autoSpikeScoreMin = 0;
        opts.autoSpikeUseArtifact = false;
        opts.autoSpikeArtifactMax = 1;
        opts.autoSpikeUseProb = false;
        opts.autoSpikeUseTemplate = false;
        opts.autoSpikeUseFocality = false;
        opts.autoSpikeUseClassic = false;
        opts.autoSpikeUseTransient = false;
        opts.autoSpikeUseExtent = false;
        opts.autoSpikeUseAid = false;
        state.navigatorAutoFbFilter = 'auto-spike';
        set_auto_spike_criteria_edits();
        recompute_auto_feedback_labels(true);
    end
    function val = read_unit_interval_edit(h, fallbackVal)
        val = fallbackVal;
        if isempty(h) || ~ishandle(h)
            return;
        end
        raw = str2double(get(h, 'String'));
        if isfinite(raw)
            val = max(0, min(1, raw));
        end
    end

    function val = read_percent_edit(h, fallbackVal)
        val = fallbackVal;
        if isempty(h) || ~ishandle(h)
            return;
        end
        raw = str2double(get(h, 'String'));
        if isfinite(raw)
            val = max(0, min(1, raw ./ 100));
        end
    end

    function val = read_checkbox_value(h, fallbackVal)
        val = logical(fallbackVal);
        if isempty(h) || ~ishandle(h)
            return;
        end
        val = logical(get(h, 'Value'));
    end

    function s = on_off(tf)
        if logical(tf)
            s = 'on';
        else
            s = 'off';
        end
    end

    function set_auto_spike_criteria_edits()
        if ~isempty(autoSpikeProbUseChk) && ishandle(autoSpikeProbUseChk)
            set(autoSpikeProbUseChk, 'Value', double(logical(opts.autoSpikeUseProb)));
        end
        if ~isempty(autoSpikeProbEdit) && ishandle(autoSpikeProbEdit)
            set(autoSpikeProbEdit, 'String', sprintf('%.2f', opts.autoSpikeProbMin), 'Enable', on_off(opts.autoSpikeUseProb));
        end
        if ~isempty(autoSpikeScoreUseChk) && ishandle(autoSpikeScoreUseChk)
            set(autoSpikeScoreUseChk, 'Value', double(logical(opts.autoSpikeUseScore)));
        end
        if ~isempty(autoSpikeScoreEdit) && ishandle(autoSpikeScoreEdit)
            set(autoSpikeScoreEdit, 'String', sprintf('%.2f', opts.autoSpikeScoreMin), 'Enable', on_off(opts.autoSpikeUseScore));
        end
        if ~isempty(autoSpikeArtifactUseChk) && ishandle(autoSpikeArtifactUseChk)
            set(autoSpikeArtifactUseChk, 'Value', double(logical(opts.autoSpikeUseArtifact)));
        end
        if ~isempty(autoSpikeArtifactEdit) && ishandle(autoSpikeArtifactEdit)
            set(autoSpikeArtifactEdit, 'String', sprintf('%.2f', opts.autoSpikeArtifactMax), 'Enable', on_off(opts.autoSpikeUseArtifact));
        end
        if ~isempty(autoSpikeTemplateUseChk) && ishandle(autoSpikeTemplateUseChk)
            set(autoSpikeTemplateUseChk, 'Value', double(logical(opts.autoSpikeUseTemplate)));
        end
        if ~isempty(autoSpikeTemplateEdit) && ishandle(autoSpikeTemplateEdit)
            set(autoSpikeTemplateEdit, 'String', sprintf('%.2f', opts.autoSpikeTemplateMin), 'Enable', on_off(opts.autoSpikeUseTemplate));
        end
        if ~isempty(autoSpikeFocalityUseChk) && ishandle(autoSpikeFocalityUseChk)
            set(autoSpikeFocalityUseChk, 'Value', double(logical(opts.autoSpikeUseFocality)));
        end
        if ~isempty(autoSpikeFocalityEdit) && ishandle(autoSpikeFocalityEdit)
            set(autoSpikeFocalityEdit, 'String', sprintf('%.2f', opts.autoSpikeFocalityMin), 'Enable', on_off(opts.autoSpikeUseFocality));
        end
        if ~isempty(autoSpikeClassicUseChk) && ishandle(autoSpikeClassicUseChk)
            set(autoSpikeClassicUseChk, 'Value', double(logical(opts.autoSpikeUseClassic)));
        end
        if ~isempty(autoSpikeClassicEdit) && ishandle(autoSpikeClassicEdit)
            set(autoSpikeClassicEdit, 'String', sprintf('%.2f', opts.autoSpikeClassicMin), 'Enable', on_off(opts.autoSpikeUseClassic));
        end
        if ~isempty(autoSpikeTransientUseChk) && ishandle(autoSpikeTransientUseChk)
            set(autoSpikeTransientUseChk, 'Value', double(logical(opts.autoSpikeUseTransient)));
        end
        if ~isempty(autoSpikeTransientEdit) && ishandle(autoSpikeTransientEdit)
            set(autoSpikeTransientEdit, 'String', sprintf('%.2f', opts.autoSpikeTransientMin), 'Enable', on_off(opts.autoSpikeUseTransient));
        end
        if ~isempty(autoSpikeExtentUseChk) && ishandle(autoSpikeExtentUseChk)
            set(autoSpikeExtentUseChk, 'Value', double(logical(opts.autoSpikeUseExtent)));
        end
        if ~isempty(autoSpikeExtentEdit) && ishandle(autoSpikeExtentEdit)
            set(autoSpikeExtentEdit, 'String', sprintf('%.0f', 100 .* opts.autoSpikeExtentMax), ...
                'Enable', on_off(opts.autoSpikeUseExtent));
        end
        if ~isempty(autoSpikeAidUseChk) && ishandle(autoSpikeAidUseChk)
            set(autoSpikeAidUseChk, 'Value', double(logical(opts.autoSpikeUseAid)));
        end
        if ~isempty(autoSpikeAidEdit) && ishandle(autoSpikeAidEdit)
            set(autoSpikeAidEdit, 'String', sprintf('%.2f', opts.autoSpikeAidMin), 'Enable', on_off(opts.autoSpikeUseAid));
        end

        enabledBg = [1.00 0.97 0.78];
        disabledBg = [0.94 0.94 0.94];
        optionalEdits = {autoSpikeScoreEdit, autoSpikeArtifactEdit, ...
            autoSpikeProbEdit, autoSpikeTemplateEdit, ...
            autoSpikeFocalityEdit, autoSpikeClassicEdit, ...
            autoSpikeTransientEdit, autoSpikeExtentEdit};
        optionalUse = [opts.autoSpikeUseScore, opts.autoSpikeUseArtifact, ...
            opts.autoSpikeUseProb, opts.autoSpikeUseTemplate, ...
            opts.autoSpikeUseFocality, opts.autoSpikeUseClassic, ...
            opts.autoSpikeUseTransient, opts.autoSpikeUseExtent];
        for iOptional = 1:numel(optionalEdits)
            if ~isempty(optionalEdits{iOptional}) && ishandle(optionalEdits{iOptional})
                if optionalUse(iOptional)
                    set(optionalEdits{iOptional}, 'BackgroundColor', enabledBg);
                else
                    set(optionalEdits{iOptional}, 'BackgroundColor', disabledBg);
                end
            end
        end
    end
    function updated = recompute_auto_feedback_labels(doRefresh)
        updated = false;
        if nargin < 1
            doRefresh = true;
        end
        ownProgress = doRefresh && ~is_ui_progress_active();
        if ownProgress
            start_ui_progress('Applying auto-spike criteria...', 0.04);
        end
        modelProb = get_numeric_col(Tfull, {'probSpike','Prob'}, nan(height(Tfull),1));
        spikeScore = get_numeric_col(Tfull, {'spikeScore','Spk'}, nan(height(Tfull),1));
        artifactScore = get_numeric_col(Tfull, {'artifactScore','Art'}, nan(height(Tfull),1));
        templateScore = get_numeric_col(Tfull, {'spikeWaveCorr','Tpl'}, nan(height(Tfull),1));
        focalityScore = get_numeric_col(Tfull, {'fieldFocalityScore','Foc'}, nan(height(Tfull),1));
        aidScore = get_numeric_col(Tfull, {'reviewAidScore','Aid'}, nan(height(Tfull),1));
        classicScore = get_numeric_col(Tfull, {'classicTransientScore','Classic'}, nan(height(Tfull),1));
        transientOnlyScore = get_numeric_col(Tfull, {'transientStrengthScore','Transient'}, nan(height(Tfull),1));
        extentFrac = get_numeric_col(Tfull, {'fieldExtentFrac','ExtentFrac'}, nan(height(Tfull),1));
        missing = {};
        if opts.autoSpikeUseScore && all(~isfinite(spikeScore)), missing{end+1} = 'spikeScore'; end
        if opts.autoSpikeUseArtifact && all(~isfinite(artifactScore)), missing{end+1} = 'artifactScore'; end
        if opts.autoSpikeUseProb && all(~isfinite(modelProb)), missing{end+1} = 'probSpike'; end
        if opts.autoSpikeUseTemplate && all(~isfinite(templateScore)), missing{end+1} = 'spikeWaveCorr'; end
        if opts.autoSpikeUseFocality && all(~isfinite(focalityScore)), missing{end+1} = 'fieldFocalityScore'; end
        if opts.autoSpikeUseAid && all(~isfinite(aidScore)), missing{end+1} = 'reviewAidScore'; end
        if opts.autoSpikeUseClassic && all(~isfinite(classicScore)), missing{end+1} = 'classicTransientScore'; end
        if opts.autoSpikeUseTransient && all(~isfinite(transientOnlyScore)), missing{end+1} = 'transientStrengthScore'; end
        if opts.autoSpikeUseExtent && all(~isfinite(extentFrac)), missing{end+1} = 'fieldExtentFrac'; end
        if ~isempty(missing)
            if ownProgress
                fail_ui_progress('Auto-spike criteria could not be applied.');
            end
            warning('Cannot update AutoFB criteria because required score(s) are missing: %s.', strjoin(missing, ', '));
            return;
        end
        update_ui_progress(0.24, 'Recomputing automatic labels...');
        extraScores = struct( ...
            'templateScore', templateScore, ...
            'focalityScore', focalityScore, ...
            'aidScore', aidScore, ...
            'classicScore', classicScore, ...
            'transientScore', transientOnlyScore, ...
            'extentScore', extentFrac);
        [Tfull.pseudoLabel, Tfull.feedbackWeight] = assign_automatic_feedback_labels( ...
            modelProb, spikeScore, artifactScore, Tfull.reviewLabel, opts, extraScores);
        updated = true;
        update_ui_progress(0.46, 'Recomputing outlier scores...');
        [Tfull.autoSpikeOutlierScore, Tfull.isAutoSpikeOutlier] = compute_auto_spike_outlier_score(Tfull, Tfull.pseudoLabel);
        Tfull.autoSpikeUseProb = repmat(logical(opts.autoSpikeUseProb), height(Tfull), 1);
        Tfull.autoSpikeProbMin = repmat(double(opts.autoSpikeProbMin), height(Tfull), 1);
        Tfull.autoSpikeUseScore = repmat(logical(opts.autoSpikeUseScore), height(Tfull), 1);
        Tfull.autoSpikeScoreMin = repmat(double(opts.autoSpikeScoreMin), height(Tfull), 1);
        Tfull.autoSpikeUseArtifact = repmat(logical(opts.autoSpikeUseArtifact), height(Tfull), 1);
        Tfull.autoSpikeArtifactMax = repmat(double(opts.autoSpikeArtifactMax), height(Tfull), 1);
        Tfull.autoSpikeUseTemplate = repmat(logical(opts.autoSpikeUseTemplate), height(Tfull), 1);
        Tfull.autoSpikeTemplateMin = repmat(double(opts.autoSpikeTemplateMin), height(Tfull), 1);
        Tfull.autoSpikeUseFocality = repmat(logical(opts.autoSpikeUseFocality), height(Tfull), 1);
        Tfull.autoSpikeFocalityMin = repmat(double(opts.autoSpikeFocalityMin), height(Tfull), 1);
        Tfull.autoSpikeUseAid = repmat(logical(opts.autoSpikeUseAid), height(Tfull), 1);
        Tfull.autoSpikeAidMin = repmat(double(opts.autoSpikeAidMin), height(Tfull), 1);
        Tfull.autoSpikeUseClassic = repmat(logical(opts.autoSpikeUseClassic), height(Tfull), 1);
        Tfull.autoSpikeClassicMin = repmat(double(opts.autoSpikeClassicMin), height(Tfull), 1);
        Tfull.autoSpikeUseTransient = repmat(logical(opts.autoSpikeUseTransient), height(Tfull), 1);
        Tfull.autoSpikeTransientMin = repmat(double(opts.autoSpikeTransientMin), height(Tfull), 1);
        Tfull.autoSpikeUseExtent = repmat(logical(opts.autoSpikeUseExtent), height(Tfull), 1);
        Tfull.autoSpikeExtentMax = repmat(double(opts.autoSpikeExtentMax), height(Tfull), 1);
        state.duplicateStateDirty = true;
        print_auto_feedback_summary();
        if doRefresh
            update_ui_progress(0.78, 'Refreshing filters and table...');
            updateReviewNavigator();
            updateProbabilityNavigator();
            drawnow;
        end
        if ownProgress
            finish_ui_progress('Auto-spike criteria applied.');
        end
    end
    function print_auto_feedback_summary()
        autoFb = get_string_col(Tfull, {'pseudoLabel','AutoFB','autoFB','automaticFeedback'}, repmat(string('review'), height(Tfull),1));
        nAuto = sum(strcmpi(strtrim(autoFb), 'auto-spike'));
        nReview = sum(strcmpi(strtrim(autoFb), 'review'));
        nHard = sum(strcmpi(strtrim(autoFb), 'hard-FP'));
        nNo = sum(strcmpi(strtrim(autoFb), 'auto-no-spike'));
        nHuman = sum(startsWith(lower(strtrim(autoFb)), 'human-'));
        spikeScoreNow = get_numeric_col(Tfull, {'spikeScore','Spk'}, nan(height(Tfull),1));
        artifactScoreNow = get_numeric_col(Tfull, {'artifactScore','Art'}, nan(height(Tfull),1));
        nMissingBase = sum((opts.autoSpikeUseScore & ~isfinite(spikeScoreNow)) | ...
            (opts.autoSpikeUseArtifact & ~isfinite(artifactScoreNow)));
        fprintf(['Auto-spike criteria: %s -> auto-spike=%d, review=%d, hard-FP=%d, ' ...
            'auto-no=%d, human=%d, missing-enabled-base=%d, total=%d.\n'], ...
            auto_spike_criteria_summary(), nAuto, nReview, nHard, nNo, ...
            nHuman, nMissingBase, height(Tfull));
    end

    function txt = auto_spike_criteria_summary()
        parts = {};
        if opts.autoSpikeUseScore
            parts{end+1} = sprintf('Spk>=%.2f', opts.autoSpikeScoreMin);
        end
        if opts.autoSpikeUseArtifact
            parts{end+1} = sprintf('Art<=%.2f', opts.autoSpikeArtifactMax);
        end
        if opts.autoSpikeUseProb
            parts{end+1} = sprintf('Prob>=%.2f', opts.autoSpikeProbMin);
        end
        if opts.autoSpikeUseTemplate
            parts{end+1} = sprintf('Tpl>=%.2f', opts.autoSpikeTemplateMin);
        end
        if opts.autoSpikeUseFocality
            parts{end+1} = sprintf('Foc>=%.2f', opts.autoSpikeFocalityMin);
        end
        if opts.autoSpikeUseAid
            parts{end+1} = sprintf('Aid>=%.2f', opts.autoSpikeAidMin);
        end
        if opts.autoSpikeUseClassic
            parts{end+1} = sprintf('Classic>=%.2f', opts.autoSpikeClassicMin);
        end
        if opts.autoSpikeUseTransient
            parts{end+1} = sprintf('Transient>=%.2f', opts.autoSpikeTransientMin);
        end
        if opts.autoSpikeUseExtent
            parts{end+1} = sprintf('Extent<=%.0f%%', 100 .* opts.autoSpikeExtentMax);
        end
        if isempty(parts)
            txt = 'none (all unreviewed candidates)';
        else
            txt = strjoin(parts, ', ');
        end
    end
    function updateProbabilityNavigator()

        if ~isempty(probAx) && isvalid(probAx)
            drawProbabilityBar(probAx);
        end

        updateProbabilityCursor();
    end

    function openProbabilityPlot()

        if isempty(probFig) || ~isvalid(probFig)
            probFig = figure('Name', sprintf('Spike probability: %s', step6Base), ...
                'Tag','SpikeScoutReviewProbability', ...
                'Color','w', ...
                'Units','normalized', ...
                'Position',opts.probabilityFigPosition, ...
                'WindowKeyPressFcn',@onKey, ...
                'CloseRequestFcn',@closeProbabilityPlot);

            probFigAx = axes('Parent', probFig, ...
                'Units','normalized', ...
                'Position',[0.065 0.23 0.91 0.64]);
            probFigScoreButton = uicontrol(probFig, 'Style','pushbutton', ...
                'String','Compute full trace', 'Units','normalized', ...
                'Position',[0.79 0.027 0.185 0.12], 'Visible','off', ...
                'TooltipString','Score the original scan interval using its saved model and settings', ...
                'Callback',@computeFullProbabilityTrace);
            drawFullProbabilityPlot();
        else
            figure(probFig);
        end

        updateProbabilityCursor();
        installShortcutKeyHandlers();
    end

    function closeProbabilityPlot(src, ~)
        if probFigScoring, return; end
        if nargin >= 1 && isvalid(src)
            delete(src);
        end
        probFig = [];
        probFigAx = [];
        probFigCursor = [];
        probFigScoreButton = [];
    end

    function drawFullProbabilityPlot()
        if isempty(scanScores)
            rows = (1:height(Tfull))';
            times = probabilityCandidateTimes(rows);
            probabilities = get_numeric_col(Tfull, {'probSpike'}, nan(size(rows)));
            use = isfinite(times) & isfinite(probabilities);
            [times, order] = sort(times(use));
            probabilities = probabilities(use);
            cutoff = NaN;
            if isfield(opts6, 'probThreshold'), cutoff = opts6.probThreshold; end
            retained = struct('centerTimeSec', times, 'probSpike', probabilities(order), ...
                'probThreshold', cutoff);
            traceLine = draw_model_score_trace(probFigAx, retained, ...
                'Saved candidates', originalScanInterval(), '.');
            title(probFigAx, sprintf('Saved candidate scores | %d retained', nnz(use)));
            isClassic = isfield(opts6, 'detectorMode') && strcmpi(opts6.detectorMode, 'classic');
            if ~isClassic
                tip = 'Compute the full score trace using the saved scan settings';
                if ~isfile(modelFile)
                    tip = 'Locate the model used for this scan and compute its score trace';
                end
                set(probFigScoreButton, 'Visible','on', 'TooltipString',tip);
            end
        else
            traceLine = draw_model_score_trace(probFigAx, scanScores, 'Full scan', [], '-');
            set(probFigScoreButton, 'Visible','off');
        end
        set(probFigAx, 'ButtonDownFcn',@onProbabilityTimeClick);
        set(traceLine, 'ButtonDownFcn',@onProbabilityTimeClick);
        probFigCursor = xline(probFigAx, 0, '-', 'Color',[0.09 0.52 0.37], ...
            'LineWidth',0.85, 'HitTest','off', 'PickableParts','none');
        updateProbabilityCursor();
    end

    function interval = originalScanInterval()
        interval = saved_scan_bounds(opts6, FsEventLocal);
    end

    function computeFullProbabilityTrace(~, ~)
        interval = originalScanInterval();
        if probFigScoring || inspection.busy || ~isempty(scanScores), return; end
        scoreModelFile = locateProbabilityModel();
        if isempty(scoreModelFile), return; end
        probFigScoring = true;
        set(probFigScoreButton, 'Enable','off', 'String','Scoring...');
        drawnow limitrate nocallbacks;
        try
            scanScores = scoreRecordingInterval(interval, @showFullProbabilityProgress, scoreModelFile);
            modelFile = scoreModelFile;
            if isgraphics(probFig), drawFullProbabilityPlot(); end
        catch ME
            probFigScoring = false;
            if isgraphics(probFigScoreButton)
                set(probFigScoreButton, 'Enable','on', 'String','Compute full trace');
                errordlg(ME.message, 'Full scan scores unavailable');
            end
            return;
        end
        probFigScoring = false;
    end

    function resolved = locateProbabilityModel()
        resolved = modelFile;
        if isfile(resolved), return; end
        resolved = '';
        [folder, stem, ext] = fileparts(modelFile);
        originalName = [stem ext];
        if ~isfolder(folder), folder = step6Dir; end
        if isempty(originalName), pattern = '*.mat'; else, pattern = originalName; end
        [file, path] = uigetfile({'*.mat','MAT model files (*.mat)'}, ...
            'Locate the model used for this candidate scan', fullfile(folder, pattern));
        if isequal(file, 0), return; end
        if ~isempty(originalName) && ~strcmpi(file, originalName)
            errordlg(sprintf('Choose the original model file (%s).', originalName), ...
                'Model differs from the saved scan');
            return;
        end
        resolved = fullfile(path, file);
    end

    function showFullProbabilityProgress(fraction, ~)
        if ~isempty(probFigScoreButton) && isgraphics(probFigScoreButton)
            set(probFigScoreButton, 'String',sprintf('Scoring %d%%', round(100*fraction)));
            drawnow limitrate nocallbacks;
        end
    end

    function updateProbabilityCursor()
        if isempty(probFigCursor) || ~isgraphics(probFigCursor), return; end
        if ~isempty(inspection.center)
            time = (double(inspection.center) - 1) ./ FsReview;
        else
            time = probabilityCandidateTimes(state.i);
        end
        if isfinite(time)
            set(probFigCursor, 'Value',time, 'Visible','on');
        else
            set(probFigCursor, 'Visible','off');
        end
    end

    function onProbabilityTimeClick(~, ~)
        if probFigScoring || inspection.busy || ~strcmp(get(probFig, 'SelectionType'), 'normal')
            return;
        end
        rows = state.navigatorListedIdx(:);
        times = probabilityCandidateTimes(rows);
        use = isfinite(times);
        if ~any(use), return; end
        rows = rows(use);
        times = times(use);
        point = get(probFigAx, 'CurrentPoint');
        [~, closest] = min(abs(times - point(1,1)));
        state.i = rows(closest);
        resetInspection();
        plotCurrent();
    end

    function t = probabilityCandidateTimes(rows)
        t = get_model_display_time_sec(rows);
        if ismember('modelCenterTimeSec', Tfull.Properties.VariableNames)
            center = double(Tfull.modelCenterTimeSec(rows));
            known = isfinite(center);
            t(known) = center(known);
        end
    end

    function drawProbabilityBar(targetAx)

        if isempty(targetAx) || ~isvalid(targetAx)
            return;
        end

        if ~ismember('probSpike', Tfull.Properties.VariableNames)
            cla(targetAx);
            title(targetAx, 'No probSpike');
            return;
        end

        N = height(Tfull);
        if isfield(state, 'navigatorListedIdx') && ~isempty(state.navigatorListedIdx)
            idxPlot = state.navigatorListedIdx(:);
        else
            idxPlot = apply_navigator_filter((1:N)', state.navigatorAutoFbFilter);
        end
        idxPlot = idxPlot(:);

        cla(targetAx, 'reset');
        set(targetAx, 'UserData', idxPlot);

        if isempty(idxPlot)
            title(targetAx, sprintf('Spike probability | %s: no listed events', state.navigatorAutoFbFilter), ...
                'FontSize', 9, 'FontWeight','bold', 'Interpreter','none');
            axis(targetAx, 'off');
            return;
        end

        nPlot = numel(idxPlot);
        x = 1:nPlot;
        p = double(Tfull.probSpike(idxPlot));

        hBar = bar(targetAx, x, p, opts.probNavigatorBarWidth, ...
            'FaceColor','flat', ...
            'EdgeColor', opts.probNavigatorEdgeColor, ...
            'LineWidth', opts.probNavigatorLineWidth);

        C = repmat([0.70 0.70 0.70], nPlot, 1);
        idxSpike = Tfull.reviewLabel(idxPlot) == 1;
        idxNo    = Tfull.reviewLabel(idxPlot) == 0;
        idxUnrev = isnan(Tfull.reviewLabel(idxPlot));

        C(idxUnrev,:) = repmat([0.70 0.70 0.70], sum(idxUnrev), 1);
        C(idxSpike,:) = repmat([0.85 0.15 0.15], sum(idxSpike), 1);
        C(idxNo,:)    = repmat([0.15 0.35 0.85], sum(idxNo), 1);

        currentPos = find(idxPlot == state.i, 1, 'first');
        if ~isempty(currentPos)
            C(currentPos,:) = [0.00 0.65 0.00];
        end

        hBar.CData = C;
        set(hBar, 'PickableParts','all', 'HitTest','on', ...
            'ButtonDownFcn', @onProbabilityBarClick, ...
            'UserData', idxPlot);
        set(targetAx, 'ButtonDownFcn', @onProbabilityBarClick);

        hold(targetAx, 'on');
        if ~isempty(currentPos)
            xline(targetAx, currentPos, 'g-', 'LineWidth', 1.4);
        end

        if isfield(opts, 'probNavigatorShowThreshold') && opts.probNavigatorShowThreshold
            if isfield(opts6, 'probThreshold')
                yline(targetAx, opts6.probThreshold, 'k--', ...
                    sprintf('thr %.2f', opts6.probThreshold), ...
                    'FontSize', 7, 'LineWidth', 0.8);
            end
        end
        hold(targetAx, 'off');

        xlim(targetAx, [0.5 nPlot+0.5]);
        ylim(targetAx, [0 1]);

        if ~isfield(opts, 'probNavigatorXLabelEvery')
            opts.probNavigatorXLabelEvery = 1;
        end

        xTicks = 1:opts.probNavigatorXLabelEvery:nPlot;
        xticks(targetAx, xTicks);
        xticklabels(targetAx, string(idxPlot(xTicks)));

        if isfield(opts, 'probNavigatorXTickRotation')
            targetAx.XTickLabelRotation = opts.probNavigatorXTickRotation;
        end

        xlabel(targetAx, 'Candidate #', 'FontSize', 8);
        ylabel(targetAx, 'p', 'FontSize', 8);
        title(targetAx, sprintf('Spike probability | %s | listed=%d | current=%d/%d', ...
            state.navigatorAutoFbFilter, nPlot, state.i, N), ...
            'FontSize', 9, 'FontWeight','bold', 'Interpreter','none');
        grid(targetAx, 'on');
    end

    function onProbabilityBarClick(src, ~)

        targetAx = [];
        if nargin >= 1 && ~isempty(src)
            if strcmpi(get(src, 'Type'), 'axes')
                targetAx = src;
            else
                targetAx = ancestor(src, 'axes');
            end
        end
        if isempty(targetAx) || ~isvalid(targetAx)
            targetAx = gca;
        end
        if isempty(targetAx) || ~isvalid(targetAx)
            return;
        end

        idxPlot = get(targetAx, 'UserData');
        if isempty(idxPlot)
            idxPlot = apply_navigator_filter((1:height(Tfull))', state.navigatorAutoFbFilter);
        end
        idxPlot = idxPlot(:);
        if isempty(idxPlot)
            return;
        end

        cp = get(targetAx, 'CurrentPoint');
        clickedX = cp(1,1);
        pos = round(clickedX);

        if isnan(pos) || pos < 1 || pos > numel(idxPlot)
            return;
        end

        state.i = idxPlot(pos);
        resetInspection();
        plotCurrent();
        updateReviewNavigator();
        drawnow;
    end

    function jumpToHighestProbUnreviewed()

    if ~ismember('probSpike', Tfull.Properties.VariableNames)
        fprintf('No probSpike column found.\n');
        return;
    end

    idxUnrev = find(isnan(Tfull.reviewLabel));
    idxUnrev = apply_region_filter(idxUnrev);

    if isempty(idxUnrev)
        fprintf('No unreviewed events remain.\n');
        return;
    end

    [~, imax] = max(Tfull.probSpike(idxUnrev));
    state.i = idxUnrev(imax);

    plotCurrent();
    updateReviewNavigator();
    drawnow;
    end



    function onMontageDropdown(src, ~)
        setMontageByIndex(round(get(src, 'Value')));
    end

    function onGfpDropdown(src, ~)
        setGfpDisplayByIndex(round(get(src, 'Value')));
    end

    function onMapDropdown(src, ~)
        setMapDisplayByIndex(round(get(src, 'Value')));
    end

    function onTimeAxisDropdown(src, ~)
        setTimeAxisByIndex(round(get(src, 'Value')));
    end

    function switchMontage(direction)
        if ~isfield(opts, 'timeCourseMontages') || isempty(opts.timeCourseMontages)
            opts.timeCourseMontages = {opts.timeCourseSensorType};
        end
        nOptions = numel(opts.timeCourseMontages);
        newIndex = mod(state.montageIndex - 1 + direction, nOptions) + 1;
        setMontageByIndex(newIndex);
    end

    function switchMapDisplay(direction)
        if ~isfield(opts, 'sensorMapDisplayOptions') || isempty(opts.sensorMapDisplayOptions)
            opts.sensorMapDisplayOptions = {'Waveforms', 'Confidence overlay', 'Signed topomap', 'Abs topomap'};
        end
        nOptions = numel(opts.sensorMapDisplayOptions);
        newIndex = mod(state.mapDisplayIndex - 1 + direction, nOptions) + 1;
        setMapDisplayByIndex(newIndex);
    end

    function setMontageByIndex(newIndex)
        nOptions = numel(opts.timeCourseMontages);
        if isnan(newIndex) || newIndex < 1 || newIndex > nOptions
            return;
        end
        state.montageIndex = round(newIndex);
        opts.timeCourseSensorType = opts.timeCourseMontages{state.montageIndex};
        if ~isempty(montageDropdown) && ishandle(montageDropdown)
            set(montageDropdown, 'Value', state.montageIndex);
        end
        fprintf('Switched montage to: %s\n', opts.timeCourseSensorType);
        plotCurrent();
        updateReviewNavigator();
        drawnow;
    end

    function setGfpDisplayByIndex(newIndex)
        nOptions = numel(opts.gfpDisplayOptions);
        if isnan(newIndex) || newIndex < 1 || newIndex > nOptions
            return;
        end
        state.gfpIndex = round(newIndex);
        opts.gfpDisplayType = opts.gfpDisplayOptions{state.gfpIndex};
        if ~isempty(gfpDropdown) && ishandle(gfpDropdown)
            set(gfpDropdown, 'Value', state.gfpIndex);
        end
        fprintf('Switched GFP display to: %s\n', opts.gfpDisplayType);
        invalidate_gfp_snap_cache();
        updateReviewNavigator();
        plotCurrent();
        drawnow;
    end

    function setMapDisplayByIndex(newIndex)
        nOptions = numel(opts.sensorMapDisplayOptions);
        if isnan(newIndex) || newIndex < 1 || newIndex > nOptions
            return;
        end
        state.mapDisplayIndex = round(newIndex);
        opts.sensorMapDisplayType = opts.sensorMapDisplayOptions{state.mapDisplayIndex};
        if ~isempty(mapDropdown) && ishandle(mapDropdown)
            set(mapDropdown, 'Value', state.mapDisplayIndex);
        end
        fprintf('Switched map display to: %s\n', opts.sensorMapDisplayType);
        plotCurrent();
        drawnow;
    end

    function setTimeAxisByIndex(newIndex)
        nOptions = numel(opts.timeAxisDisplayOptions);
        if isnan(newIndex) || newIndex < 1 || newIndex > nOptions
            return;
        end
        state.timeAxisIndex = round(newIndex);
        opts.timeAxisDisplayType = opts.timeAxisDisplayOptions{state.timeAxisIndex};
        if ~isempty(timeAxisDropdown) && ishandle(timeAxisDropdown)
            set(timeAxisDropdown, 'Value', state.timeAxisIndex);
        end
        fprintf('Switched time axis to: %s\n', opts.timeAxisDisplayType);
        plotCurrent();
        drawnow;
    end

    function onSensorMapWindowEdit(~, ~)
        oldWin = opts.sensorMapWinSec;
        startSec = str2double(get(mapWinStartEdit, 'String'));
        endSec = str2double(get(mapWinEndEdit, 'String'));
        if isnan(startSec) || isnan(endSec) || startSec >= endSec
            warning('Sensor map window must have start < end, e.g. -0.15 and 0.15 seconds.');
            opts.sensorMapWinSec = oldWin;
            updateSensorMapWindowEdits();
            return;
        end
        if startSec < opts.reviewWinSec(1) || endSec > opts.reviewWinSec(2)
            warning('Sensor map window must stay inside the review display window %.2f to %.2f sec.', opts.reviewWinSec(1), opts.reviewWinSec(2));
            opts.sensorMapWinSec = oldWin;
            updateSensorMapWindowEdits();
            return;
        end
        maxWinSec = 2;
        if abs(startSec) > maxWinSec || abs(endSec) > maxWinSec
            warning('Sensor map window is limited to +/- %.1f seconds for display speed.', maxWinSec);
            opts.sensorMapWinSec = oldWin;
            updateSensorMapWindowEdits();
            return;
        end
        opts.sensorMapWinSec = [startSec endSec];
        updateSensorMapWindowEdits();
        fprintf('Sensor waveform map window changed to %.3f to %.3f sec.\n', opts.sensorMapWinSec(1), opts.sensorMapWinSec(2));
        plotCurrent();
        drawnow;
    end

    function updateSensorMapWindowEdits()
        if ~isempty(mapWinStartEdit) && ishandle(mapWinStartEdit)
            set(mapWinStartEdit, 'String', sprintf('%.2f', opts.sensorMapWinSec(1)));
        end
        if ~isempty(mapWinEndEdit) && ishandle(mapWinEndEdit)
            set(mapWinEndEdit, 'String', sprintf('%.2f', opts.sensorMapWinSec(2)));
        end
    end

    function onReviewWindowEdit(~, ~)
        startSec = str2double(get(winStartEdit, 'String'));
        endSec = str2double(get(winEndEdit, 'String'));
        window = [startSec endSec];
        issue = trace_window_validation(window);
        if ~isempty(issue)
            warning('%s', issue);
            updateReviewWindowEdits();
            return;
        end
        opts.traceWinSec = window;
        updateReviewWindowEdits();
        fprintf('Review display window changed to %.3f to %.3f sec.\n', window);
        plotCurrent();
        drawnow;
    end

    function updateReviewWindowEdits()
        if ~isempty(winStartEdit) && ishandle(winStartEdit)
            set(winStartEdit, 'String', sprintf('%.15g', opts.traceWinSec(1)));
        end
        if ~isempty(winEndEdit) && ishandle(winEndEdit)
            set(winEndEdit, 'String', sprintf('%.15g', opts.traceWinSec(2)));
        end
    end

    function onTimeCourseScaleEdit(~, ~)
        ampVal = str2double(get(ampScaleEdit, 'String'));
        gapVal = str2double(get(traceGapEdit, 'String'));
        if isnan(ampVal) || ampVal <= 0
            ampVal = opts.timeCourseAmpMultiplier;
        end
        if isnan(gapVal) || gapVal <= 0
            gapVal = opts.timeCourseOffset;
        end
        opts.timeCourseAmpMultiplier = ampVal;
        opts.timeCourseOffset = gapVal;
        set(ampScaleEdit, 'String', sprintf('%.2f', opts.timeCourseAmpMultiplier));
        set(traceGapEdit, 'String', sprintf('%.2f', opts.timeCourseOffset));
        plotCurrent();
        drawnow;
    end

    function onListedMarkersCheckbox(src, ~)
        opts.showListedEventMarkers = logical(get(src, 'Value'));
        plotCurrent();
        drawnow;
    end

    function onAutoSpikeMarkersCheckbox(src, ~)
        opts.showAutoSpikeEventMarkers = logical(get(src, 'Value'));
        plotCurrent();
        drawnow;
    end

    function markerX = compute_listed_event_plot_positions(currentSampleLocal, currentEventTimeSec)
        markerX = [];
        if ~isfield(opts, 'showListedEventMarkers') || ~opts.showListedEventMarkers
            return;
        end
        if isfield(state, 'navigatorListedIdx') && ~isempty(state.navigatorListedIdx)
            idxListed = state.navigatorListedIdx(:);
        else
            idxListed = apply_navigator_filter((1:height(Tfull))', state.navigatorAutoFbFilter);
        end
        markerX = compute_event_plot_positions(idxListed, currentSampleLocal, currentEventTimeSec);
    end

    function markerX = compute_auto_spike_event_plot_positions(currentSampleLocal, currentEventTimeSec)
        markerX = [];
        if ~isfield(opts, 'showAutoSpikeEventMarkers') || ~opts.showAutoSpikeEventMarkers
            return;
        end
        autoFb = get_string_col(Tfull, {'pseudoLabel','AutoFB','autoFB','automaticFeedback'}, ...
            repmat(string('review'), height(Tfull), 1));
        idxAuto = find(strcmpi(strtrim(autoFb), 'auto-spike'));
        idxAuto = apply_region_filter(idxAuto);
        markerX = compute_event_plot_positions(idxAuto, currentSampleLocal, currentEventTimeSec);
    end

    function markerX = compute_event_plot_positions(rowIdx, currentSampleLocal, currentEventTimeSec)
        markerX = [];
        rowIdx = rowIdx(:);
        rowIdx = rowIdx(rowIdx >= 1 & rowIdx <= numel(eventSampleLocal));
        if isempty(rowIdx)
            return;
        end
        % Correct timing only for events near the visible window. This keeps
        % opening and scrolling fast even when the list contains thousands.
        markerPadSec = max(abs(double(opts.traceWinSec(:)))) + ...
            max(abs(double(opts.peakSearchSec(:)))) + 0.05;
        candidateSamples = double(eventSampleLocal(rowIdx));
        isNear = abs(candidateSamples - double(currentSampleLocal)) <= ...
            max(1, round(markerPadSec .* FsReview));
        rowIdx = rowIdx(isNear);
        if isempty(rowIdx)
            return;
        end
        samples = get_export_event_samples(rowIdx);
        markerX = (double(samples(:)) - double(currentSampleLocal)) ./ FsReview;
        if isfield(opts, 'timeAxisDisplayType') && strcmpi(char(string(opts.timeAxisDisplayType)), 'MEG time')
            if isempty(currentEventTimeSec) || ~isfinite(currentEventTimeSec)
                currentEventTimeSec = 0;
            end
            markerX = markerX + currentEventTimeSec;
        end
        lo = min(opts.currentTimeAxisRange);
        hi = max(opts.currentTimeAxisRange);
        markerX = markerX(markerX >= lo & markerX <= hi);
        markerX = unique(round(markerX .* FsReview) ./ FsReview);
    end

    function onEventTimingDropdown(src, ~)
        setEventTimingByIndex(round(get(src, 'Value')));
    end

    function setEventTimingByIndex(newIndex)
        if ~isfinite(newIndex) || newIndex < 1 || newIndex > numel(opts.eventTimingModeOptions)
            return;
        end
        start_ui_progress('Changing event timing mode...', 0.04);
        cleanupTimingProgress = onCleanup(@() stop_ui_progress_if_active( ...
            'Event timing update stopped before completion.')); %#ok<NASGU>
        update_ui_progress(0.08, 'Preparing event timing...');
        state.eventTimingIndex = round(newIndex);
        state.eventTimingMode = normalize_event_timing_mode(opts.eventTimingModeOptions{state.eventTimingIndex});
        state.snapToGfpPeak = ~strcmp(state.eventTimingMode, 'candidate');
        opts.eventTimingModeDefault = state.eventTimingMode;
        opts.snapToGfpPeakDefault = state.snapToGfpPeak;
        opts.mergeDuplicateTimepointsDefault = state.mergeDuplicateTimepoints;
        if ~isempty(eventTimingDropdown) && ishandle(eventTimingDropdown)
            set(eventTimingDropdown, 'Value', state.eventTimingIndex);
        end
        state.duplicateStateDirty = true;
        state.exportBusy = false;
        if ismember('gfpSnapUsed', Tfull.Properties.VariableNames) && state.i >= 1 && state.i <= height(Tfull)
            Tfull.gfpSnapUsed(state.i) = state.snapToGfpPeak;
        end
        fprintf('Event timing mode: %s\n', strrep(state.eventTimingMode, '_', ' '));
        plotCurrent();
        updateReviewNavigator();
        drawnow;
        finish_ui_progress(sprintf('Event timing: %s.', ...
            strrep(state.eventTimingMode, '_', ' ')));
    end

    function onMergeDuplicateCheckbox(src, ~)
        start_ui_progress('Applying duplicate-event setting...', 0.04);
        cleanupDuplicateProgress = onCleanup(@() stop_ui_progress_if_active( ...
            'Duplicate-event update stopped before completion.')); %#ok<NASGU>
        state.mergeDuplicateTimepoints = logical(get(src, 'Value'));
        if state.mergeDuplicateTimepoints && strcmp(state.eventTimingMode, 'candidate')
            state.eventTimingMode = 'gfp_peak';
            state.eventTimingIndex = 2;
            state.snapToGfpPeak = true;
            opts.eventTimingModeDefault = state.eventTimingMode;
            opts.snapToGfpPeakDefault = true;
            if ~isempty(eventTimingDropdown) && ishandle(eventTimingDropdown)
                set(eventTimingDropdown, 'Value', state.eventTimingIndex);
            end
        end
        state.duplicateStateDirty = true;
        state.exportBusy = false;
        update_ui_progress(0.12, 'Updating duplicate groups for the current list...');
        plotCurrent();
        updateReviewNavigator();
        print_duplicate_summary();
        drawnow;
        finish_ui_progress(sprintf('Duplicate merging is %s.', ...
            on_off(state.mergeDuplicateTimepoints)));
    end

    function jumpToEventNumber()

        answer = inputdlg( ...
            sprintf('Enter event number, 1 to %d:', height(Tfull)), ...
            'Jump to event', ...
            [1 40], ...
            {num2str(state.i)});

        if isempty(answer)
            return;
        end

        newIdx = str2double(answer{1});

        if isnan(newIdx) || newIdx < 1 || newIdx > height(Tfull)
            warning('Invalid event number.');
            return;
        end
        if isempty(apply_region_filter(round(newIdx)))
            fprintf('Event %d is outside the selected region (%s).\n', round(newIdx), opts.navigatorRegionFilter);
            return;
        end

        state.i = round(newIdx);
        plotCurrent();
        updateReviewNavigator();
    end


    function jumpToNextUnreviewed()

        N = height(Tfull);
        allIdx = (1:N)';

        eligible = false(N,1);
        eligible(apply_region_filter(allIdx)) = true;
        idx = find(isnan(Tfull.reviewLabel) & eligible & allIdx > state.i, 1, 'first');

        % wrap around
        if isempty(idx)
            idx = find(isnan(Tfull.reviewLabel) & eligible, 1, 'first');
        end

        if isempty(idx)
            fprintf('No unreviewed events remain.\n');
            return;
        end

        state.i = idx;
        plotCurrent();
        updateReviewNavigator();
    end


    function jumpToReviewedLabel(labelValue, direction)

        N = height(Tfull);
        allIdx = (1:N)';
        eligible = false(N,1);
        eligible(apply_region_filter(allIdx)) = true;

        if direction > 0
            idx = find(Tfull.reviewLabel == labelValue & eligible & allIdx > state.i, 1, 'first');

            % wrap around
            if isempty(idx)
                idx = find(Tfull.reviewLabel == labelValue & eligible, 1, 'first');
            end
        else
            idx = find(Tfull.reviewLabel == labelValue & eligible & allIdx < state.i, 1, 'last');

            % wrap around
            if isempty(idx)
                idx = find(Tfull.reviewLabel == labelValue & eligible, 1, 'last');
            end
        end

        if isempty(idx)
            if labelValue == 1
                fprintf('No reviewed spike events yet.\n');
            else
                fprintf('No reviewed no-spike events yet.\n');
            end
            return;
        end

        state.i = idx;
        plotCurrent();
        updateReviewNavigator();
    end


    function setLabelAndNext(labelValue)
        if ~isempty(inspection.center) || inspection.busy
            if ~inspection.busy && ~isempty(inspectionStatus) && isgraphics(inspectionStatus)
                set(inspectionStatus, 'String', 'Use Candidate view to label');
            end
            return;
        end

        if isempty(apply_region_filter(state.i))
            finish_ui_progress(sprintf('Choose a candidate in %s before labeling.', opts.navigatorRegionFilter));
            return;
        end

        labeledIdx = state.i;

        if isnan(labelValue)
            Tfull.reviewLabel(labeledIdx) = NaN;
            Tfull.reviewType{labeledIdx} = 'unsure';
            Tfull.reviewNotes{labeledIdx} = 'unsure';
        elseif labelValue == 1
            Tfull.reviewLabel(labeledIdx) = 1;
            Tfull.reviewType{labeledIdx} = 'true_spike';
            Tfull.reviewNotes{labeledIdx} = '';
        elseif labelValue == 0
            Tfull.reviewLabel(labeledIdx) = 0;
            Tfull.reviewType{labeledIdx} = 'false_positive';
            Tfull.reviewNotes{labeledIdx} = '';
        end

        fprintf('Event %d labeled: %s\n', labeledIdx, label_to_text(labelValue));
        state.duplicateStateDirty = true;

        advance_candidate(1);

        plotCurrent();
        updateReviewNavigator();
        drawnow;

    end


    function goBack()
        advance_candidate(-1);
        plotCurrent();
        updateReviewNavigator();
        drawnow;
    end


    function goNext()
        advance_candidate(1);
        plotCurrent();
        updateReviewNavigator();
        drawnow;
    end

    function advance_candidate(direction)
        if strcmpi(opts.navigatorRegionFilter, 'All regions')
            state.i = max(1, min(height(Tfull), state.i + direction));
            return;
        end
        rows = apply_navigator_filter((1:height(Tfull))', state.navigatorAutoFbFilter);
        if direction > 0
            row = rows(find(rows > state.i, 1, 'first'));
        else
            row = rows(find(rows < state.i, 1, 'last'));
        end
        if ~isempty(row), state.i = row; end
    end


    function switchGfpDisplay(direction)

        if ~isfield(opts, 'gfpDisplayOptions') || isempty(opts.gfpDisplayOptions)
            opts.gfpDisplayOptions = {'Global'};
        end

        nOptions = numel(opts.gfpDisplayOptions);
        newIndex = mod(state.gfpIndex - 1 + direction, nOptions) + 1;
        setGfpDisplayByIndex(newIndex);
    end


    function samples = get_export_event_samples(rowIdx)

        rowIdx = rowIdx(:);
        samples = eventSampleLocal(rowIdx);
        mode = normalize_event_timing_mode(state.eventTimingMode);
        if ~strcmp(mode, 'candidate')
            ensure_gfp_snap_for_rows(rowIdx);
            gfpSamples = eventSampleLocalGfpPeak(rowIdx);
            goodGfp = isfinite(gfpSamples) & gfpSamples > 1;
            samples(goodGfp) = gfpSamples(goodGfp);
        end
        if strcmp(mode, 'spike_onset')
            onsetSamples = eventSampleLocalSpikeOnset(rowIdx);
            goodOnset = isfinite(onsetSamples) & onsetSamples > 1;
            samples(goodOnset) = onsetSamples(goodOnset);
        end
        samples = round(samples);
    end

    function sources = get_export_time_sources(rowIdx)
        rowIdx = rowIdx(:);
        sources = repmat({'model_candidate'}, numel(rowIdx), 1);
        mode = normalize_event_timing_mode(state.eventTimingMode);
        if strcmp(mode, 'candidate')
            return;
        end
        ensure_gfp_snap_for_rows(rowIdx);
        gfpSamples = eventSampleLocalGfpPeak(rowIdx);
        goodGfp = isfinite(gfpSamples) & gfpSamples > 1;
        sources(goodGfp) = {'gfp_peak'};
        sources(~goodGfp) = {'model_candidate_fallback'};
        if strcmp(mode, 'spike_onset')
            onsetSamples = eventSampleLocalSpikeOnset(rowIdx);
            goodOnset = isfinite(onsetSamples) & onsetSamples > 1;
            sources(goodGfp & ~goodOnset) = {'gfp_peak_fallback'};
            sources(goodOnset) = {'spike_onset'};
        end
    end

    function tSec = get_export_display_time_sec(rowIdx)
        samples = get_export_event_samples(rowIdx);
        [~, tSec, ~] = local_sample_to_eve_clock(samples, FsReview, fs_hdr, first_samp);
        tSec = tSec(:);
        if numel(tSec) == 1
            tSec = tSec(1);
        end
    end

    function tSec = get_cached_export_display_time_sec(rowIdx)
        rowIdx = rowIdx(:);
        tSec = get_numeric_col(Tfull, {'exportEventTimeSec'}, nan(height(Tfull),1));
        tSec = double(tSec(rowIdx));
        if numel(tSec) == 1, tSec = tSec(1); end
    end

    function tSec = get_cached_gfp_display_time_sec(rowIdx)
        rowIdx = rowIdx(:);
        tSec = nan(numel(rowIdx),1);
        gfpSamples = get_numeric_col(Tfull, {'gfpPeakSampleLocal'}, nan(height(Tfull),1));
        gfpSamples = double(gfpSamples(rowIdx));
        good = isfinite(gfpSamples) & gfpSamples > 1;
        if any(good)
            [~, tGood, ~] = local_sample_to_eve_clock(gfpSamples(good), FsReview, fs_hdr, first_samp);
            tSec(good) = double(tGood(:));
        end
        if numel(tSec) == 1, tSec = tSec(1); end
    end

    function offsetMs = get_cached_gfp_snap_offset_ms(rowIdx)
        rowIdx = rowIdx(:);
        offsetMs = get_numeric_col(Tfull, {'gfpSnapOffsetMs'}, nan(height(Tfull),1));
        offsetMs = double(offsetMs(rowIdx));
        if numel(offsetMs) == 1, offsetMs = offsetMs(1); end
    end
    function tSec = local_sample_to_display_time_sec(sampleLocal)
        [~, tSec, ~] = local_sample_to_eve_clock(sampleLocal, FsReview, fs_hdr, first_samp);
    end

    function tSec = get_model_display_time_sec(rowIdx)
        rowIdx = rowIdx(:);
        if ismember('modelEventTimeSec', Tfull.Properties.VariableNames)
            tSec = double(Tfull.modelEventTimeSec(rowIdx));
        else
            [~, tSec, ~] = local_sample_to_eve_clock(eventSampleLocal(rowIdx), FsReview, fs_hdr, first_samp);
        end
        if numel(tSec) == 1, tSec = tSec(1); end
    end

    function tSec = get_gfp_display_time_sec(rowIdx)
        rowIdx = rowIdx(:);
        if isfield(state, 'snapToGfpPeak') && state.snapToGfpPeak
            ensure_gfp_snap_for_rows(rowIdx);
        end
        tSec = nan(numel(rowIdx),1);
        if ismember('gfpPeakTimeSec', Tfull.Properties.VariableNames)
            tSec = double(Tfull.gfpPeakTimeSec(rowIdx));
        end
        if numel(tSec) == 1, tSec = tSec(1); end
    end

    function offsetMs = get_gfp_snap_offset_ms(rowIdx)
        rowIdx = rowIdx(:);
        if isfield(state, 'snapToGfpPeak') && state.snapToGfpPeak
            ensure_gfp_snap_for_rows(rowIdx);
        end
        offsetMs = nan(numel(rowIdx),1);
        if ismember('gfpSnapOffsetMs', Tfull.Properties.VariableNames)
            offsetMs = double(Tfull.gfpSnapOffsetMs(rowIdx));
        end
        if numel(offsetMs) == 1, offsetMs = offsetMs(1); end
    end

    function update_active_timing_columns(rowIdx)
        rowIdx = rowIdx(:);
        rowIdx = rowIdx(rowIdx >= 1 & rowIdx <= height(Tfull));
        if isempty(rowIdx)
            return;
        end
        samples = get_export_event_samples(rowIdx);
        [exportSampleAbs, displayTimeSec, exportFileTimeSec] = local_sample_to_eve_clock(samples, FsReview, fs_hdr, first_samp);
        Tfull.exportEventSampleLocal(rowIdx) = double(samples(:));
        Tfull.exportEventSampleAbs(rowIdx) = double(exportSampleAbs(:));
        Tfull.exportEventTimeSec(rowIdx) = double(displayTimeSec(:));
        Tfull.exportEventTimeFileSec(rowIdx) = double(exportFileTimeSec(:));
        Tfull.exportTimeSource(rowIdx) = get_export_time_sources(rowIdx);
    end

    function ensure_all_candidate_times()
        fields = {'gfpDisplayType','reviewWinSec','peakSearchSec','onsetBaselineSec', ...
            'onsetSearchSec','onsetThresholdMad','onsetSustainMad','onsetSustainMs', ...
            'onsetSmoothMs','onsetMinPeakFraction','onsetMinSnr'};
        settings = struct();
        for k = 1:numel(fields)
            settings.(fields{k}) = opts.(fields{k});
        end
        mode = normalize_event_timing_mode(state.eventTimingMode);
        sameSettings = isequaln(state.tableTimingSettings, settings);
        if state.tableTimingReady && sameSettings && strcmp(state.tableTimingMode, mode)
            return;
        end
        state.tableTimingBusy = true;
        state.tableTimingReady = false;
        try
            if ~sameSettings
                invalidate_gfp_snap_cache();
            end
            update_ui_progress(0.10, 'Updating active times for every candidate...');
            update_active_timing_columns((1:height(Tfull))');
            state.tableTimingSettings = settings;
            state.tableTimingMode = mode;
            state.tableTimingReady = true;
        catch ME
            state.tableTimingBusy = false;
            rethrow(ME);
        end
        state.tableTimingBusy = false;
    end

    function txt = duplicate_status_text(rowIdx)
        txt = '';
        if ~ismember('gfpDuplicateN', Tfull.Properties.VariableNames) || rowIdx < 1 || rowIdx > height(Tfull)
            return;
        end
        nDup = Tfull.gfpDuplicateN(rowIdx);
        if ~isfinite(nDup) || nDup <= 1
            return;
        end
        if ismember('gfpDuplicateKeep', Tfull.Properties.VariableNames) && Tfull.gfpDuplicateKeep(rowIdx)
            txt = sprintf('keep/%d', nDup);
        elseif ismember('gfpDuplicateOf', Tfull.Properties.VariableNames) && isfinite(Tfull.gfpDuplicateOf(rowIdx))
            txt = sprintf('dup>%d', round(Tfull.gfpDuplicateOf(rowIdx)));
        else
            txt = 'dup';
        end
    end

    function print_duplicate_summary()
        if ~isfield(state, 'mergeDuplicateTimepoints') || ~state.mergeDuplicateTimepoints
            fprintf('Merge duplicate timepoints: off (window %.1f ms)\n', opts.snapDedupWindowMs);
            return;
        end
        keepMask = true(height(Tfull),1);
        if ismember('gfpDuplicateKeep', Tfull.Properties.VariableNames)
            keepMask = logical(Tfull.gfpDuplicateKeep);
        end
        scopeRows = (1:height(Tfull))';
        if isfield(state, 'duplicateScopeRows')
            scopeRows = state.duplicateScopeRows(:);
        end
        scopeRows = normalize_duplicate_scope(scopeRows);
        nTotal = numel(scopeRows);
        nKeep = sum(keepMask(scopeRows));
        autoFb = get_string_col(Tfull, {'pseudoLabel','AutoFB','autoFB','automaticFeedback'}, repmat(string('review'), height(Tfull), 1));
        isAuto = strcmpi(strtrim(autoFb), 'auto-spike');
        nAuto = sum(isAuto(scopeRows));
        nAutoKeep = sum(isAuto(scopeRows) & keepMask(scopeRows));
        fprintf('Merge duplicate timepoints: on for current list (window %.1f ms). Kept %d/%d rows; auto-spike kept %d/%d.\n', ...
            opts.snapDedupWindowMs, nKeep, nTotal, nAutoKeep, nAuto);
    end

    function update_duplicate_state(forceUpdate, rowScope)
        if nargin < 1
            forceUpdate = false;
        end
        if nargin < 2
            rowScope = (1:height(Tfull))';
        end
        rowScope = normalize_duplicate_scope(rowScope);
        scopeUnchanged = isfield(state, 'duplicateScopeRows') && ...
            isequal(state.duplicateScopeRows(:), rowScope);
        if ~forceUpdate && isfield(state, 'duplicateStateDirty') && ...
                ~state.duplicateStateDirty && scopeUnchanged
            return;
        end
        [keep, groupId, duplicateOf, groupN] = compute_duplicate_state_for_rows(rowScope);
        Ndup = height(Tfull);
        Tfull.gfpDuplicateKeep = keep;
        Tfull.gfpDuplicateGroup = groupId;
        Tfull.gfpDuplicateOf = duplicateOf;
        Tfull.gfpDuplicateN = groupN;
        Tfull.gfpDuplicateWindowMs = repmat(double(opts.snapDedupWindowMs), Ndup, 1);
        state.duplicateScopeRows = rowScope;
        state.duplicateStateDirty = false;
    end

    function rowScope = normalize_duplicate_scope(rowScope)
        rowScope = round(double(rowScope(:)));
        rowScope = rowScope(isfinite(rowScope) & rowScope >= 1 & rowScope <= height(Tfull));
        rowScope = unique(rowScope, 'stable');
    end

    function [keep, groupId, duplicateOf, groupN] = compute_duplicate_state_for_rows(rowScope)
        Ndup = height(Tfull);
        keep = true(Ndup,1);
        groupId = nan(Ndup,1);
        duplicateOf = nan(Ndup,1);
        groupN = ones(Ndup,1);
        rowScope = normalize_duplicate_scope(rowScope);
        if isfield(state, 'mergeDuplicateTimepoints') && state.mergeDuplicateTimepoints && ~isempty(rowScope)
            if is_ui_progress_active()
                update_ui_progress(0.18, 'Resolving active event times...');
            end
            samples = get_export_event_samples(rowScope);
            if is_ui_progress_active()
                update_ui_progress(0.66, 'Grouping nearby event times...');
            end
            good = isfinite(samples) & samples > 1;
            winSamples = max(1, round((double(opts.snapDedupWindowMs) ./ 1000) .* FsReview));
            rowsGood = rowScope(good);
            samplesGood = double(samples(good));
            [samplesSorted, order] = sort(samplesGood);
            rowsSorted = rowsGood(order);
            rr = 1;
            gg = 0;
            progressEvery = max(1, ceil(max(1, numel(rowsSorted)) ./ 40));
            while rr <= numel(rowsSorted)
                if is_ui_progress_active() && (rr == 1 || mod(rr-1, progressEvery) == 0)
                    frac = 0.66 + 0.14 .* double(rr-1) ./ max(1, numel(rowsSorted));
                    update_ui_progress(frac, sprintf('Grouping duplicate events: %d/%d...', rr, numel(rowsSorted)));
                end
                ss = rr;
                while ss < numel(rowsSorted) && (samplesSorted(ss+1) - samplesSorted(rr)) <= winSamples
                    ss = ss + 1;
                end
                rowsGroup = rowsSorted(rr:ss);
                gg = gg + 1;
                keepRow = choose_duplicate_keep_row(rowsGroup);
                keep(rowsGroup) = false;
                keep(keepRow) = true;
                groupId(rowsGroup) = gg;
                duplicateOf(rowsGroup) = keepRow;
                groupN(rowsGroup) = numel(rowsGroup);
                rr = ss + 1;
            end
        end
        if is_ui_progress_active()
            update_ui_progress(0.82, 'Finalizing duplicate-event groups...');
        end
    end

    function keepRow = choose_duplicate_keep_row(rowsGroup)
        rowsGroup = rowsGroup(:);
        if numel(rowsGroup) == 1
            keepRow = rowsGroup(1);
            return;
        end
        prob = get_numeric_col(Tfull, {'probSpike','Prob'}, nan(height(Tfull),1));
        aid = get_numeric_col(Tfull, {'reviewAidScore','Aid'}, nan(height(Tfull),1));
        tpl = get_numeric_col(Tfull, {'spikeWaveCorr','Tpl'}, nan(height(Tfull),1));
        snapMs = get_gfp_snap_offset_ms(rowsGroup);
        score = prob(rowsGroup);
        score(~isfinite(score)) = -Inf;
        aidLocal = aid(rowsGroup); aidLocal(~isfinite(aidLocal)) = 0;
        tplLocal = tpl(rowsGroup); tplLocal(~isfinite(tplLocal)) = 0;
        snapLocal = abs(snapMs(:)); snapLocal(~isfinite(snapLocal)) = 0;
        score = score + 0.01 .* aidLocal + 0.001 .* tplLocal - 0.0001 .* snapLocal;
        if ismember('reviewLabel', Tfull.Properties.VariableNames)
            lab = Tfull.reviewLabel(rowsGroup);
            score(lab == 1) = score(lab == 1) + 10;
            score(lab == 0) = score(lab == 0) - 10;
        end
        [~, jj] = max(score);
        keepRow = rowsGroup(jj);
    end

    function invalidate_gfp_snap_cache()
        state.tableTimingReady = false;
        eventSampleLocalGfpPeak = eventSampleLocal;
        if ismember('gfpPeakSampleLocal', Tfull.Properties.VariableNames)
            Tfull.gfpPeakSampleLocal(:) = NaN;
        end
        if ismember('gfpPeakTimeSec', Tfull.Properties.VariableNames)
            Tfull.gfpPeakTimeSec(:) = NaN;
        end
        if ismember('gfpSnapOffsetMs', Tfull.Properties.VariableNames)
            Tfull.gfpSnapOffsetMs(:) = NaN;
        end
        if ismember('gfpSnapUsed', Tfull.Properties.VariableNames)
            Tfull.gfpSnapUsed(:) = false;
        end
        if ismember('gfpPeakSource', Tfull.Properties.VariableNames)
            Tfull.gfpPeakSource(:) = {''};
        end
        eventSampleLocalSpikeOnset(:) = NaN;
        Tfull.spikeOnsetSampleLocal(:) = NaN;
        Tfull.spikeOnsetTimeSec(:) = NaN;
        Tfull.onsetToGfpPeakMs(:) = NaN;
        Tfull.onsetConfidence(:) = NaN;
        Tfull.onsetSnr(:) = NaN;
        Tfull.onsetValid(:) = false;
        Tfull.onsetMethod(:) = {''};
        Tfull.spikeOnsetSource(:) = {''};
        state.duplicateStateDirty = true;
        state.exportBusy = false;
    end

    function ensure_gfp_snap_for_rows(rowIdx)

        rowIdx = unique(rowIdx(:));
        rowIdx = rowIdx(rowIdx >= 1 & rowIdx <= height(Tfull));
        nSnapRows = numel(rowIdx);
        snapProgressEvery = max(1, ceil(max(1, nSnapRows) ./ 50));

        for rr = 1:nSnapRows
            ii = rowIdx(rr);
            if opts.headlessAutoExport && (rr == 1 || mod(rr, snapProgressEvery) == 0 || rr == nSnapRows)
                report_review_startup_progress(opts, 0.91 + 0.04 .* rr ./ max(1,nSnapRows), ...
                    sprintf('Aligning GFP/onset times: %d/%d...',rr,nSnapRows));
            end
            if nSnapRows > 1 && (mod(rr, snapProgressEvery) == 0 || rr == nSnapRows)
                update_ui_progress(0.15 + 0.40 .* (rr ./ nSnapRows), ...
                    sprintf('Aligning GFP/onset timing %d of %d...', rr, nSnapRows));
            end

            sourceOk = false;
            if ismember('gfpPeakSource', Tfull.Properties.VariableNames)
                try
                    sourceOk = strcmpi(char(Tfull.gfpPeakSource{ii}), char(opts.gfpDisplayType));
                catch
                    sourceOk = false;
                end
            end
            onsetSourceOk = false;
            onsetAttempted = false;
            if ismember('spikeOnsetSource', Tfull.Properties.VariableNames)
                try
                    onsetSourceOk = strcmpi(char(Tfull.spikeOnsetSource{ii}), char(opts.gfpDisplayType));
                catch
                    onsetSourceOk = false;
                end
            end
            if ismember('onsetMethod', Tfull.Properties.VariableNames)
                try
                    onsetAttempted = ~isempty(strtrim(char(Tfull.onsetMethod{ii})));
                catch
                    onsetAttempted = false;
                end
            end
            gfpCached = isfinite(Tfull.gfpPeakSampleLocal(ii)) && ...
                eventSampleLocalGfpPeak(ii) > 1 && sourceOk;
            onsetNeeded = strcmp(normalize_event_timing_mode(state.eventTimingMode), 'spike_onset');
            if gfpCached && (~onsetNeeded || (onsetSourceOk && onsetAttempted))
                continue;
            end

            c0 = eventSampleLocal(ii);
            nPre0  = round(abs(opts.reviewWinSec(1)) * FsReview);
            nPost0 = round(abs(opts.reviewWinSec(2)) * FsReview);
            idx0 = (c0-nPre0):(c0+nPost0);

            if min(idx0) < 1 || max(idx0) > size(dataMat,2)
                continue;
            end

            XmegRaw0 = single(dataMat(megModelIdx, idx0));
            if numel(mu) == size(XmegRaw0,1)
                XmegZ0 = bsxfun(@rdivide, bsxfun(@minus, XmegRaw0, mu), sig);
            else
                XmegZ0 = robust_display_scale(XmegRaw0, 'per_channel', 98, [], 1.0);
            end

            t0 = ((idx0(:) - c0) ./ FsReview)';
            gfp0 = sqrt(mean(XmegZ0.^2, 1));
            [regionGfp0, regionNames0] = compute_regional_gfp(XmegZ0, layout);
            [gfpPlot0, ~] = select_gfp_trace(gfp0, regionGfp0, regionNames0, opts.gfpDisplayType);

            peakLo0 = max(1, round((opts.peakSearchSec(1) - opts.reviewWinSec(1)) * FsReview));
            peakHi0 = min(numel(t0), round((opts.peakSearchSec(2) - opts.reviewWinSec(1)) * FsReview));

            if peakHi0 > peakLo0 && numel(gfpPlot0) >= peakHi0
                gfpLocal0 = gfpPlot0(peakLo0:peakHi0);
                if any(isfinite(gfpLocal0))
                    [~, iLocalPlot0] = max(gfpLocal0);
                    iPeakPlot0 = peakLo0 + iLocalPlot0 - 1;
                else
                    iPeakPlot0 = nearest_idx(t0, 0);
                end
            else
                iPeakPlot0 = nearest_idx(t0, 0);
            end

            snap0 = idx0(iPeakPlot0);
            eventSampleLocalGfpPeak(ii) = snap0;
            Tfull.gfpPeakSampleLocal(ii) = double(snap0);
            Tfull.gfpPeakTimeSec(ii) = local_sample_to_display_time_sec(snap0);
            Tfull.gfpSnapOffsetMs(ii) = 1000 .* double(snap0 - eventSampleLocal(ii)) ./ FsReview;
            Tfull.gfpSnapUsed(ii) = logical(state.snapToGfpPeak);
            if ismember('gfpPeakSource', Tfull.Properties.VariableNames)
                Tfull.gfpPeakSource{ii} = char(opts.gfpDisplayType);
            end

            [iOnset0, onsetConfidence0, onsetSnr0, onsetMethod0] = ...
                estimate_spike_onset_from_peak(XmegZ0, iPeakPlot0, FsReview, opts);
            if isfinite(iOnset0) && iOnset0 >= 1 && iOnset0 <= numel(idx0)
                onset0 = idx0(iOnset0);
                eventSampleLocalSpikeOnset(ii) = onset0;
                Tfull.spikeOnsetSampleLocal(ii) = double(onset0);
                Tfull.spikeOnsetTimeSec(ii) = local_sample_to_display_time_sec(onset0);
                Tfull.onsetToGfpPeakMs(ii) = 1000 .* double(snap0 - onset0) ./ FsReview;
                Tfull.onsetValid(ii) = true;
            else
                eventSampleLocalSpikeOnset(ii) = NaN;
                Tfull.spikeOnsetSampleLocal(ii) = NaN;
                Tfull.spikeOnsetTimeSec(ii) = NaN;
                Tfull.onsetToGfpPeakMs(ii) = NaN;
                Tfull.onsetValid(ii) = false;
            end
            Tfull.onsetConfidence(ii) = onsetConfidence0;
            Tfull.onsetSnr(ii) = onsetSnr0;
            Tfull.onsetMethod{ii} = onsetMethod0;
            Tfull.spikeOnsetSource{ii} = char(opts.gfpDisplayType);
        end
    end


    function saveReview()

        start_ui_progress('Preparing review save...', 0.04);
        cleanupSaveProgress = onCleanup(@() stop_ui_progress_if_active( ...
            'Review save stopped before completion.')); %#ok<NASGU>

        % Save any open terminology edits together with the main review.
        saveOpenNavigatorGlossaryIfNeeded();
        update_ui_progress(0.12, 'Preparing event timing...');

        eventSampleLocalExport = get_export_event_samples((1:height(Tfull))');
        [exportEventSampleAbs, exportDisplayTimeSec, exportEventTimeFileSec] = ...
            local_sample_to_eve_clock(eventSampleLocalExport, FsReview, fs_hdr, first_samp);
        Tfull.exportEventSampleLocal = eventSampleLocalExport(:);
        Tfull.exportEventSampleAbs = exportEventSampleAbs(:);
        Tfull.exportEventTimeSec = exportDisplayTimeSec(:);
        Tfull.exportEventTimeFileSec = exportEventTimeFileSec(:);
        Tfull.exportEventTimeClock = repmat({'mne_browse_raw_start_seconds'}, height(Tfull), 1);
        Tfull.exportTimeSource = get_export_time_sources((1:height(Tfull))');
        opts.eventTimingModeDefault = state.eventTimingMode;
        opts.snapToGfpPeakDefault = state.snapToGfpPeak;
        Treviewed = Tfull;
        opts.mergeDuplicateTimepointsDefault = state.mergeDuplicateTimepoints;
        opts.autoEveParityVersion = 1;
        update_ui_progress(0.78, 'Event timing complete; preparing saved tables...');
        idxReviewedExport = find(~isnan(Treviewed.reviewLabel));
        if isfield(state, 'mergeDuplicateTimepoints') && state.mergeDuplicateTimepoints
            [reviewKeep, reviewGroup, reviewDuplicateOf, reviewGroupN] = ...
                compute_duplicate_state_for_rows(idxReviewedExport);
            Treviewed.gfpDuplicateKeep = reviewKeep;
            Treviewed.gfpDuplicateGroup = reviewGroup;
            Treviewed.gfpDuplicateOf = reviewDuplicateOf;
            Treviewed.gfpDuplicateN = reviewGroupN;
            Treviewed.gfpDuplicateWindowMs = repmat(double(opts.snapDedupWindowMs), height(Treviewed), 1);
            idxReviewedExport = idxReviewedExport(reviewKeep(idxReviewedExport));
        end

        update_ui_progress(0.82, 'Writing review MAT file...');
        save(outMat, ...
            'Treviewed','eventSampleLocal','eventSampleLocalGfpPeak','eventSampleLocalSpikeOnset', ...
            'eventSampleLocalExport','opts','opts6','rawFile','FsReview','chanLabels', ...
            '-v7.3');

        update_ui_progress(0.90, 'Writing review CSV file...');
        writetable(Treviewed, outCsv);
        update_ui_progress(0.95, 'Writing review Excel file...');
        writetable(Treviewed, outXlsx);

        if isfield(opts, 'exportReviewedEve') && opts.exportReviewedEve
            update_ui_progress(0.97, 'Writing reviewed EVE file...');

            TreviewedExport = Treviewed(idxReviewedExport,:);
            eventSampleReviewedExport = eventSampleLocalExport(idxReviewedExport);

            reviewedEveFile = export_reviewed_eve_file( ...
                TreviewedExport, eventSampleReviewedExport, rawFile, FsReview, ...
                opts.reviewedSpikeCode, opts.reviewedNoSpikeCode, outMat);

            fprintf('Saved reviewed EVE file:\n%s\n', reviewedEveFile);
        end

        nReviewed = sum(~isnan(Treviewed.reviewLabel));
        nSpike = sum(Treviewed.reviewLabel == 1);
        nNo = sum(Treviewed.reviewLabel == 0);

        fprintf('\nSaved review:\n%s\n%s\n%s\n', outMat, outCsv, outXlsx);
        fprintf('Reviewed: %d/%d | Spike=%d | No-spike=%d\n', ...
            nReviewed, height(Treviewed), nSpike, nNo);
        finish_ui_progress(sprintf('Review saved: %d of %d event(s) reviewed.', ...
            nReviewed, height(Treviewed)));
    end


    function reviewedEveFile = exportReviewedEveOnly(showMessage)
        if nargin < 1 || isempty(showMessage), showMessage = true; end
        reviewedEveFile = '';
        if is_export_busy(), return; end
        set_export_buttons_busy(true, 'Exporting reviewed...');
        cleanupExportButtons = onCleanup(@() set_export_buttons_busy(false)); %#ok<NASGU>
        start_ui_progress('Preparing reviewed EVE export...', 0.04);
        cleanupExportProgress = onCleanup(@() stop_ui_progress_if_active( ...
            'Reviewed EVE export stopped before completion.')); %#ok<NASGU>

        idxReviewed = find(~isnan(Tfull.reviewLabel));
        if isempty(idxReviewed)
            fprintf('No manually reviewed spike/no-spike events to export.\n');
            fail_ui_progress('No reviewed events to export.');
            if showMessage
                warndlg('Label an event as Spike or No spike before exporting reviewed EVE.', ...
                    'No reviewed events');
            end
            return;
        end

        try
            update_ui_progress(0.25, sprintf('Preparing timing for %d reviewed event(s)...', numel(idxReviewed)));
            update_active_timing_columns(idxReviewed);
            if isfield(state, 'mergeDuplicateTimepoints') && state.mergeDuplicateTimepoints
                [reviewKeep, ~, ~, ~] = compute_duplicate_state_for_rows(idxReviewed);
                idxReviewed = idxReviewed(reviewKeep(idxReviewed));
            end
            eventReviewed = get_export_event_samples(idxReviewed);
            TreviewedExport = Tfull(idxReviewed,:);
            update_ui_progress(0.82, 'Writing reviewed EVE file only...');
            reviewedEveFile = export_reviewed_eve_file( ...
                TreviewedExport, eventReviewed, rawFile, FsReview, ...
                opts.reviewedSpikeCode, opts.reviewedNoSpikeCode, outMat);
            fprintf('Exported reviewed EVE only:\n%s\n', reviewedEveFile);
            fprintf('Review edits remain in memory. Use Save review to persist review state and tables.\n');
            finish_ui_progress(sprintf('Reviewed EVE exported: %d event(s); review not saved.', numel(idxReviewed)));
            if showMessage
                msgbox(sprintf(['Exported %d reviewed event(s) to EVE only:\n%s\n\n' ...
                    'Review edits remain in memory. Use Save review to persist them.'], ...
                    numel(idxReviewed), reviewedEveFile), 'Reviewed EVE exported', 'help');
            end
        catch ME
            reviewedEveFile = '';
            fail_ui_progress('Reviewed EVE export failed.');
            if ~showMessage
                rethrow(ME); % Do not launch mbrowse after an export failure.
            end
            warning('Could not export reviewed EVE.\n%s', ME.message);
            errordlg(sprintf('Could not export reviewed EVE.\n%s', ME.message), ...
                'Reviewed EVE export failed');
        end
    end


    function openMbrowse()

        if is_export_busy(), return; end
        % Browsing/exporting must not implicitly save review MAT/CSV/XLSX.
        reviewedEveFile = exportReviewedEveOnly(false);

        fprintf('\nLaunching mbrowse for raw FIF:\n%s\n', rawFile);

        if ~isempty(reviewedEveFile) && isfile(reviewedEveFile)
            fprintf('Reviewed EVE file available:\n%s\n', reviewedEveFile);
        else
            fprintf('No reviewed EVE was exported for this request.\n');
        end
        fprintf('Review edits remain in memory; use Save review to persist them.\n');

        % Launch mbrowse in a detached shell so MATLAB stays responsive.
        % Redirecting stdin/stdout/stderr prevents MATLAB from waiting on mbrowse.
        drawnow;
        logFile = fullfile(tempdir, 'mbrowse_launch.log');
        cmd = sprintf(['bash -lc ''nohup mbrowse "%s" > "%s" 2>&1 < /dev/null &'''], ...
            rawFile, logFile);

        [status, msg] = system(cmd);
        pause(0.2);
        drawnow;

        if status ~= 0
            warning('Could not launch mbrowse.\nCommand: %s\nMessage:\n%s', cmd, msg);
        else
            fprintf('mbrowse launch requested. Log: %s\n', logFile);
        end
    end


    function saveAndQuit()

        saveReview();
        closeReviewFigures();
    end


    function quitWithoutSaving()

        fprintf('\nQuit without saving. Recent review changes in this GUI session were not written.\n');
        closeReviewFigures();
    end


    function closeReviewFigures()

        if exist('plotFig','var') && ~isempty(plotFig) && isvalid(plotFig)
            delete(plotFig);
        end

        if exist('probFig','var') && ~isempty(probFig) && isvalid(probFig)
            delete(probFig);
        end

        if exist('navFig','var') && ~isempty(navFig) && isvalid(navFig)
            delete(navFig);
        end

        if exist('fig','var') && ~isempty(fig) && isvalid(fig)
            uiresume(fig);
            delete(fig);
        end
    end


    function installShortcutKeyHandlers()
        try
            if ~isempty(fig) && ishandle(fig)
                set(fig, 'WindowKeyPressFcn', @onKey);
            end
        catch
        end
        try
            if ~isempty(navFig) && ishandle(navFig)
                set(navFig, 'WindowKeyPressFcn', @onKey);
            end
        catch
        end
        try
            if ~isempty(plotFig) && ishandle(plotFig)
                set(plotFig, 'WindowKeyPressFcn', @onKey);
            end
        catch
        end
        try
            if ~isempty(probFig) && ishandle(probFig)
                set(probFig, 'WindowKeyPressFcn', @onKey);
            end
        catch
        end

        h = [];
        try, h = [h; findall(fig, 'Type', 'uicontrol')]; catch, end
        try, h = [h; findall(fig, 'Type', 'uitable')]; catch, end
        try, h = [h; findall(fig, 'Type', 'axes')]; catch, end
        try
            if ~isempty(navFig) && ishandle(navFig)
                h = [h; findall(navFig, 'Type', 'uicontrol')];
                h = [h; findall(navFig, 'Type', 'uitable')];
                h = [h; findall(navFig, 'Type', 'axes')];
            end
        catch
        end
        try
            if ~isempty(plotFig) && ishandle(plotFig)
                h = [h; findall(plotFig, 'Type', 'uicontrol')];
                h = [h; findall(plotFig, 'Type', 'uitable')];
                h = [h; findall(plotFig, 'Type', 'axes')];
            end
        catch
        end
        try
            if ~isempty(probFig) && ishandle(probFig)
                h = [h; findall(probFig, 'Type', 'uicontrol')];
                h = [h; findall(probFig, 'Type', 'uitable')];
                h = [h; findall(probFig, 'Type', 'axes')];
            end
        catch
        end

        for kk = 1:numel(h)
            try
                if strcmpi(get(h(kk), 'Type'), 'uicontrol')
                    styleName = get(h(kk), 'Style');
                    if strcmpi(styleName, 'edit')
                        continue;
                    end
                end
                set(h(kk), 'KeyPressFcn', @onKey);
            catch
            end
        end
    end

    function onKey(source, event)

        % Figure-level WindowKeyPressFcn also receives keys typed into
        % uicontrol edit boxes. Do not navigate, label, save, or quit while
        % the user is editing a numeric value.
        if is_numeric_edit_focused(source)
            return;
        end
        if ~isempty(inspection.center) && strcmpi(event.Key, 'escape')
            returnToCandidate([], []);
            return;
        end

        switch lower(event.Key)

            case {'1','numpad1'}
                setLabelAndNext(1);

            case {'0','numpad0'}
                setLabelAndNext(0);

            case {'u'}
                setLabelAndNext(NaN);

            case {'n','rightarrow','space'}
                goNext();

            case {'b','leftarrow'}
                goBack();

            case {'s'}
                saveReview();

            case {'q','escape'}
                if strcmpi(event.Key, 'q') && has_shift_modifier(event)
                    quitWithoutSaving();
                else
                    saveAndQuit();
                end

            case {'j'}
                jumpToEventNumber();

            case {'x'}
                jumpToNextUnreviewed();

            case {'z'}
                jumpToReviewedLabel(1, -1);   % previous spike

            case {'c'}
                jumpToReviewedLabel(1, +1);   % next spike

            case {'a'}
                jumpToReviewedLabel(0, -1);   % previous no-spike

            case {'d'}
                jumpToReviewedLabel(0, +1);   % next no-spike
            case {'m'}
                openMbrowse();
            case {'h'}
                jumpToHighestProbUnreviewed();

            case {'g'}
                if has_shift_modifier(event)
                    switchGfpDisplay(-1);
                else
                    switchGfpDisplay(+1);
                end

            case {'t'}
                if has_shift_modifier(event)
                    switchMapDisplay(-1);
                else
                    switchMapDisplay(+1);
                end

            case {'v'}
                if has_shift_modifier(event)
                    switchMontage(-1);
                else
                    switchMontage(+1);
                end
        end
    end

    function tf = is_numeric_edit_focused(source)
        tf = false;
        eventFigure = [];

        try
            if ~isempty(source) && ishandle(source)
                if strcmpi(get(source, 'Type'), 'figure')
                    eventFigure = source;
                else
                    eventFigure = ancestor(source, 'figure');
                end
            end
        catch
            eventFigure = [];
        end

        if isempty(eventFigure) || ~ishandle(eventFigure)
            try, eventFigure = gcbf; catch, eventFigure = []; end
        end
        if isempty(eventFigure) || ~ishandle(eventFigure)
            return;
        end

        activeObject = [];
        try, activeObject = get(eventFigure, 'CurrentObject'); catch, end
        if isempty(activeObject) || ~ishandle(activeObject)
            return;
        end

        try
            tf = strcmpi(get(activeObject, 'Type'), 'uicontrol') && ...
                strcmpi(get(activeObject, 'Style'), 'edit');
        catch
            tf = false;
        end
    end

    function tf = has_shift_modifier(event)

        tf = false;

        try
            modifiers = event.Modifier;
        catch
            return;
        end

        if isempty(modifiers)
            return;
        end

        if iscell(modifiers)
            tf = any(strcmpi(modifiers, 'shift'));
        else
            tf = any(strcmpi(cellstr(modifiers), 'shift'));
        end
    end
end

%% ========================================================================
% Helper functions
% ========================================================================

function [centerSec, sample, interval] = recording_time_jump(timeText, Fs, nSamples)
parts = strsplit(timeText, ',', 'CollapseDelimiters', false);
assert(numel(parts) <= 2, 'SpikeScout:JumpTime', 'Enter a time or a start and end time separated by a comma.');
lastSec = (nSamples - 1) / Fs;
unitSuffix = '\s*(seconds?|secs?|s)$';
startSec = str2double(regexprep(strtrim(parts{1}), unitSuffix, '', 'ignorecase'));
assert(isreal(startSec) && isfinite(startSec) && startSec >= 0 && startSec <= lastSec, ...
    'SpikeScout:JumpTime', 'Enter a recording time between 0 and %.6g seconds.', lastSec);
interval = [];
centerSec = startSec;
if numel(parts) == 2 && ~isempty(strtrim(parts{2}))
    endSec = str2double(regexprep(strtrim(parts{2}), unitSuffix, '', 'ignorecase'));
    assert(isreal(endSec) && isfinite(endSec) && endSec > startSec && endSec <= lastSec, ...
        'SpikeScout:JumpInterval', 'The end time must follow the start and be at most %.6g seconds.', lastSec);
    bounds = round([startSec endSec] * Fs);
    assert(bounds(2) > bounds(1), 'SpikeScout:JumpInterval', ...
        'Choose an interval that spans at least two recording samples.');
    interval = bounds / Fs;
    centerSec = mean(interval);
end
sample = round(centerSec * Fs) + 1;
end

function [samples, limits] = centered_inspection_window(centerSec, interval, traceWinSec, Fs, nSamples)
halfSpan = max(diff(traceWinSec) / 2, 1 / Fs);
if ~isempty(interval)
    halfSpan = max(halfSpan, max(abs(interval - centerSec)));
end
limits = centerSec + [-halfSpan halfSpan];
first = max(1, floor(limits(1) * Fs) + 1);
last = min(nSamples, ceil(limits(2) * Fs) + 1);
samples = first:last;
end

function interval = saved_scan_bounds(opts, fs)
interval = [];
if all(isfield(opts, {'scanActualStartSec','scanActualEndSec'}))
    bounds = [opts.scanActualStartSec opts.scanActualEndSec];
    if valid_scan_bounds(bounds)
        interval = double(bounds);
        return;
    end
end
if all(isfield(opts, {'scanFirstCenterSampleLocal','scanLastCenterSampleLocal'})) && ...
        isnumeric(fs) && isscalar(fs) && isfinite(fs) && fs > 0
    samples = [opts.scanFirstCenterSampleLocal opts.scanLastCenterSampleLocal];
    if isnumeric(samples) && isreal(samples) && numel(samples) == 2 && ...
            all(isfinite(samples) & samples >= 1 & samples == round(samples))
        bounds = (double(samples) - 1) / fs;
        if valid_scan_bounds(bounds), interval = bounds; end
    end
end
end

function tf = valid_scan_bounds(bounds)
tf = isnumeric(bounds) && isreal(bounds) && numel(bounds) == 2 && ...
    all(isfinite(bounds(:))) && bounds(1) >= 0 && bounds(2) > bounds(1);
end

function tf = valid_scan_score_trace(scores)
tf = isstruct(scores) && isscalar(scores) && ...
    all(isfield(scores, {'centerTimeSec','probSpike','probThreshold'}));
if ~tf, return; end
t = scores.centerTimeSec;
p = scores.probSpike;
cutoff = scores.probThreshold;
tf = isnumeric(t) && isreal(t) && isvector(t) && ~isempty(t) && ...
    all(isfinite(t(:)) & t(:) >= 0) && all(diff(t(:)) > 0) && ...
    isnumeric(p) && isreal(p) && isvector(p) && numel(p) == numel(t) && ...
    all(isnan(p(:)) | (p(:) >= 0 & p(:) <= 1)) && ...
    isnumeric(cutoff) && isreal(cutoff) && isscalar(cutoff) && ...
    isfinite(cutoff) && cutoff >= 0 && cutoff <= 1;
end

function traceLine = draw_model_score_trace(ax, scores, label, interval, style)
cla(ax, 'reset');
t = scores.centerTimeSec(:);
p = scores.probSpike(:);
if numel(t) == 1, style = '.'; end
traceLine = plot(ax, t, p, style, 'Color',[0.10 0.35 0.70], 'LineWidth',1.0);
cutoff = scores.probThreshold;
if isnumeric(cutoff) && isscalar(cutoff) && isfinite(cutoff)
    yline(ax, cutoff, '--', 'Original cutoff', 'Color',[0.38 0.40 0.44], ...
        'HitTest','off', 'PickableParts','none');
end
if isempty(interval) && ~isempty(t)
    interval = [t(1) t(end)];
end
if numel(interval) == 2
    if interval(1) == interval(2)
        interval = [max(0, interval(1)-0.5) interval(2)+0.5];
    end
    xlim(ax, interval);
end
ylim(ax, [0 1]);
xlabel(ax, 'Recording time (s)');
ylabel(ax, 'Model P');
title(ax, sprintf('%s | %d of %d windows scored', label, nnz(isfinite(p)), numel(p)));
grid(ax, 'on');
end

function idx = filter_region_rows(idx, regions, selected)
% Match the same dominant sensor region shown in the candidate table.
idx = idx(:);
if strcmpi(strtrim(char(selected)), 'All regions') || isempty(idx)
    return;
end
regions = strtrim(cellstr(regions));
missing = cellfun(@isempty, regions) | strcmpi(regions, '<missing>') | strcmpi(regions, 'NaN');
regions(missing) = {'unknown'};
idx = idx(strcmpi(regions(idx), strtrim(char(selected))));
end

function XmegZ = scale_review_meg(XmegRaw, mu, sig)
XmegRaw = single(XmegRaw);
if numel(mu) == size(XmegRaw, 1)
    XmegZ = bsxfun(@rdivide, bsxfun(@minus, XmegRaw, mu), sig);
else
    XmegZ = robust_display_scale(XmegRaw, 'per_channel', 98, [], 1.0);
end
end

function issue = trace_window_validation(window)
issue = '';
if ~isnumeric(window) || ~isreal(window) || numel(window) ~= 2 || ...
        any(~isfinite(window(:))) || window(1) > -0.001 || window(2) < 0.001
    issue = 'Review window must have a negative start and positive end, e.g. -0.75 and 0.75 seconds.';
elseif any(abs(window(:)) > 10)
    issue = 'Review window is limited to +/- 10 seconds for display speed.';
end
end

function X = read_review_bandpass(rawFile, hdr, labels, samples, Fs, nSamples, bandHz)
assert(hdr.Fs == Fs && hdr.nSamples * hdr.nTrials == nSamples, ...
    'Raw data and review data have different sample grids.');
[found, rawRows] = ismember(labels, hdr.label);
assert(all(found), 'Could not match displayed channels to raw data.');

% Filter with real data around the visible window to reduce edge effects.
padding = ceil(Fs * min(5, max(1, 3/bandHz(1))));
first = max(1, samples(1) - padding);
last = min(nSamples, samples(end) + padding);
X = ft_read_data(rawFile, 'header', hdr, 'chanindx', rawRows(:).', ...
    'begsample', first, 'endsample', last);
assert(isequal(size(X), [numel(rawRows) last-first+1]), ...
    'Raw data reader returned an unexpected trace size.');
finiteRows = all(isfinite(X), 2);
if any(finiteRows)
    X(finiteRows, :) = ft_preproc_bandpassfilter(double(X(finiteRows, :)), ...
        Fs, bandHz, 4, 'but', 'twopass');
end
X = X(:, samples-first+1);
end

function [dataMat, chanLabels, Fs] = load_meg_for_review(rawFile, opts, opts6)

cfg = [];
cfg.dataset = rawFile;
cfg.continuous = 'yes';

if isfield(opts, 'reviewLoadChannels')
    cfg.channel = opts.reviewLoadChannels;
else
    cfg.channel = 'MEG';
end

% Match Step 6 display preprocessing if available
if opts.matchStep6Bandpass && isfield(opts6, 'useBandpass') && opts6.useBandpass

    fprintf('Applying display bandpass %.1f-%.1f Hz...\n', ...
        opts6.bpFreq(1), opts6.bpFreq(2));

    cfg.bpfilter   = 'yes';
    cfg.bpfreq     = opts6.bpFreq;
    cfg.bpfilttype = 'but';

    if isfield(opts6, 'bpOrder')
        cfg.bpfiltord = opts6.bpOrder;
    else
        cfg.bpfiltord = 4;
    end

    cfg.bpfiltdir = 'twopass';
end

try
    data = ft_preprocessing(cfg);
catch ME
    warning('Could not load requested review channels. Falling back to MEG only.\n%s', ME.message);
    cfg.channel = 'MEG';
    data = ft_preprocessing(cfg);
end

if isfield(cfg, 'bpfilter') && strcmp(cfg.bpfilter, 'yes')
    data = restore_unfiltered_review_triggers(data, rawFile);
end
Fs = data.fsample;
dataMat = data.trial{1};
chanLabels = data.label(:);
end

function rows = review_stim_rows(labels)
rows = ~cellfun('isempty', regexpi(labels(:), '^\s*STI\s*[0-9]+\s*$', 'once'));
end

function data = restore_unfiltered_review_triggers(data, rawFile)
rows = review_stim_rows(data.label);
if ~any(rows), return; end
cfg = [];
cfg.dataset = rawFile;
cfg.continuous = 'yes';
cfg.channel = data.label(rows);
try
    triggers = ft_preprocessing(cfg);
    [found, order] = ismember(data.label(rows), triggers.label);
    assert(all(found) && numel(triggers.trial) == 1 && ...
        size(triggers.trial{1}, 2) == size(data.trial{1}, 2) && ...
        triggers.fsample == data.fsample && isequal(triggers.time{1}, data.time{1}), ...
        'SpikeScout:TriggerTiming', 'Unfiltered triggers do not match the review time grid.');
    data.trial{1}(rows, :) = triggers.trial{1}(order, :);
catch ME
    data.trial{1}(rows, :) = NaN;
    warning('Could not load unfiltered review triggers.\n%s', ME.message);
end
end

function map = load_review_eeg_map(map, step6Dir)
if ~isempty(map), return; end
mapFile = fullfile(step6Dir, 'SpikeScout_EEG_Channel_Map.csv');
if ~isfile(mapFile), return; end
try
    T = readtable(mapFile, 'TextType', 'string');
    assert(all(ismember({'Electrode','FIFChannel'}, T.Properties.VariableNames)), ...
        'SpikeScout:EEGMapColumns', 'Expected Electrode and FIFChannel columns.');
    parsed = [cellstr(string(T.Electrode)), cellstr(string(T.FIFChannel))];
    SpikeScout_EEG_Montage_Traces(zeros(0,0), cell(0,1), 'Bipolar-NegativeUp', parsed);
    map = parsed;
    fprintf('Loaded %d EEG channel mappings from %s\n', size(map, 1), mapFile);
catch ME
    warning('Could not load EEG channel map %s.\n%s', mapFile, ME.message);
end
end

function notice = eeg_montage_notice(chanLabels, labels, missingRows, map)
notice = {};
eegRows = ~strncmpi(labels, 'ECG', 3) & ~strncmpi(labels, 'STI', 3);
if ~all(missingRows(eegRows)), return; end

numbered = ~cellfun('isempty', regexpi(chanLabels(:), '^\s*EEG[\s_-]*[0-9]+\s*$', 'once'));
if any(numbered) && isempty(map)
    notice = {'Numbered EEG channels are loaded.', ...
        'Add SpikeScout_EEG_Channel_Map.csv beside the candidate MAT.'};
elseif ~isempty(map)
    notice = {'The channel map did not resolve any EEG traces for this montage.', ...
        'Check that its FIFChannel labels match the recording.'};
else
    notice = {'No loaded EEG channels match this montage.', ...
        'Check the FIF channel labels and the reviewer load log.'};
end
end

function eventSampleLocal = get_candidate_local_samples(Tfull, FsReview, fs_hdr, first_samp, FsEventLocal)

names = Tfull.Properties.VariableNames;

FsReview = double(FsReview);
if nargin < 5 || isempty(FsEventLocal) || ~isfinite(FsEventLocal) || FsEventLocal <= 0
    FsEventLocal = FsReview;
else
    FsEventLocal = double(FsEventLocal);
end

if ismember('refinedSampleLocal', names)
    eventSampleSrc = double(Tfull.refinedSampleLocal(:));
    eventSampleLocal = round((eventSampleSrc - 1) ./ FsEventLocal .* FsReview) + 1;

elseif ismember('modelCenterSampleLocal', names)
    eventSampleSrc = double(Tfull.modelCenterSampleLocal(:));
    eventSampleLocal = round((eventSampleSrc - 1) ./ FsEventLocal .* FsReview) + 1;

elseif ismember('eventSample', names)
    eventSampleAbs = double(Tfull.eventSample(:));
    eventSampleLocal = round((eventSampleAbs - first_samp) ./ fs_hdr .* FsReview) + 1;

elseif ismember('sample', names)
    eventSampleAbs = double(Tfull.sample(:));
    eventSampleLocal = round((eventSampleAbs - first_samp) ./ fs_hdr .* FsReview) + 1;

elseif ismember('eventTimeSec', names)
    eventTimeAbs = double(Tfull.eventTimeSec(:));
    eventTimeRel = eventTimeAbs - first_samp ./ fs_hdr;
    eventSampleLocal = round(eventTimeRel .* FsReview) + 1;

elseif ismember('time_sec', names)
    eventTimeAbs = double(Tfull.time_sec(:));
    eventTimeRel = eventTimeAbs - first_samp ./ fs_hdr;
    eventSampleLocal = round(eventTimeRel .* FsReview) + 1;

else
    error('Could not find event sample/time columns in Tfull.');
end
end

function [mu, sig] = get_display_mu_sig(S, opts6, C)

mu = [];
sig = [];

if isfield(S, 'opts') && isfield(opts6, 'datasetFile') && isfile(opts6.datasetFile)
    [mu, sig] = load_mu_sig(opts6.datasetFile);
end

if isempty(mu) || isempty(sig) || numel(mu) ~= C
    mu = zeros(C,1,'single');
    sig = ones(C,1,'single');
else
    mu = single(mu(:));
    sig = single(sig(:));
end

sig(sig == 0 | isnan(sig)) = 1;
mu(isnan(mu)) = 0;
end

function [mu, sig] = load_mu_sig(datasetFile)

info = whos('-file', datasetFile);
names = {info.name};

if all(ismember({'mu','sig'}, names))
    S = load(datasetFile, 'mu','sig');
    mu = S.mu;
    sig = S.sig;

elseif ismember('dataset', names)
    S = load(datasetFile, 'dataset');
    if isfield(S.dataset,'mu') && isfield(S.dataset,'sig')
        mu = S.dataset.mu;
        sig = S.dataset.sig;
    else
        mu = [];
        sig = [];
    end
else
    mu = [];
    sig = [];
end
end

function txt = label_to_text(v)

if isnan(v)
    txt = 'UNSURE';
elseif v == 1
    txt = 'SPIKE';
elseif v == 0
    txt = 'NO-SPIKE';
else
    txt = 'UNKNOWN';
end
end

function layout = get_sensor_layout(data, chanLabels, opts)

layout = struct();

try
    cfg = [];
    cfg.layout = opts.layoutFile;
    cfg.channel = chanLabels;
    cfg.skipscale = 'yes';
    cfg.skipcomnt = 'yes';

    lay = ft_prepare_layout(cfg, data);

    labels = lay.label(:);
    pos = lay.pos;

    bad = strcmp(labels,'COMNT') | strcmp(labels,'SCALE');
    labels = labels(~bad);
    pos = pos(~bad,:);

    [tf, loc] = ismember(chanLabels, labels);

    layout.label = chanLabels;
    layout.pos = nan(numel(chanLabels),2);
    layout.pos(tf,:) = pos(loc(tf),:);

    miss = ~tf;
    if any(miss)
        warning('%d channels missing from layout. Filling missing channels on circle.', sum(miss));

        theta = linspace(0,2*pi,sum(miss)+1)';
        theta(end) = [];
        layout.pos(miss,:) = [cos(theta), sin(theta)];
    end

catch ME
    warning('Could not prepare FieldTrip layout %s: %s. Using circle fallback.', ...
        opts.layoutFile, ME.message);

    n = numel(chanLabels);
    theta = linspace(0,2*pi,n+1)';
    theta(end) = [];

    layout.label = chanLabels;
    layout.pos = [cos(theta), sin(theta)];
end

p = layout.pos;
p = p - mean(p,1,'omitnan');

mx = max(abs(p), [], 'all');

if mx > 0
    p = p ./ mx;
end

layout.pos = p;
end

function plot_sensor_topomap_at_peak(ax, Xz, layout, iPeak, modeName, opts)

if nargin < 6
    opts = struct();
end

axes(ax);
cla(ax);

if isempty(Xz) || isempty(layout) || ~isfield(layout, 'pos') || iPeak < 1 || iPeak > size(Xz,2)
    text(0.5, 0.5, 'Topomap unavailable', 'HorizontalAlignment', 'center');
    axis(ax, 'off');
    return;
end

mapIdx = select_sensor_map_channels(layout.label, opts.sensorMapSensorType);
if isempty(mapIdx)
    mapIdx = (1:size(Xz,1))';
end
mapIdx = mapIdx(mapIdx >= 1 & mapIdx <= size(Xz,1) & mapIdx <= size(layout.pos,1));

pos = layout.pos(mapIdx,:);
val = double(Xz(mapIdx, iPeak));

valid = all(isfinite(pos),2) & isfinite(val(:));
pos = pos(valid,:);
val = val(valid);

if isempty(val)
    text(0.5, 0.5, 'Topomap unavailable', 'HorizontalAlignment', 'center');
    axis(ax, 'off');
    return;
end

if strcmpi(modeName, 'abs')
    plotVal = abs(val);
    clim = [0 max(plotVal)];
    titleText = 'Abs topomap at local GFP peak';
else
    plotVal = val;
    maxAbs = max(abs(plotVal));
    if maxAbs <= 0 || ~isfinite(maxAbs)
        maxAbs = 1;
    end
    clim = [-maxAbs maxAbs];
    titleText = 'Signed topomap at local GFP peak';
end

scatter(ax, pos(:,1), pos(:,2), 46, plotVal, 'filled', ...
    'MarkerEdgeColor', [0.25 0.25 0.25], 'LineWidth', 0.25);
axis(ax, 'equal');
axis(ax, 'off');
colormap(ax, parula);
if all(isfinite(clim)) && clim(2) > clim(1)
    caxis(ax, clim);
end
% colorbar(ax);
title(ax, titleText, 'Interpreter', 'none');

if isfield(opts, 'sensorMapShowLabels') && opts.sensorMapShowLabels
    hold(ax, 'on');
    every = 12;
    if isfield(opts, 'sensorMapLabelEvery')
        every = max(1, opts.sensorMapLabelEvery);
    end
    labelIdx = 1:every:numel(mapIdx);
    for ii = labelIdx
        if ii <= numel(mapIdx)
            text(ax, pos(ii,1), pos(ii,2), char(string(layout.label(mapIdx(ii)))), ...
                'FontSize', 5, 'Color', [0.2 0.2 0.2], ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
        end
    end
    hold(ax, 'off');
end
end

function plot_sensor_waveform_map_mbrowse(ax, t, Xz, layout, opts)

if ~isfield(opts, 'sensorMapTimeScale')
    opts.sensorMapTimeScale = 0.12;
end

if ~isfield(opts, 'sensorMapAmpScale')
    opts.sensorMapAmpScale = 0.045;
end

if ~isfield(opts, 'maxSensorWaveforms')
    opts.maxSensorWaveforms = size(Xz,1);
end

if ~isfield(opts, 'sensorMapShowLabels')
    opts.sensorMapShowLabels = true;
end

if ~isfield(opts, 'sensorMapLabelEvery')
    opts.sensorMapLabelEvery = 6;
end

if ~isfield(opts, 'sensorMapLabelFontSize')
    opts.sensorMapLabelFontSize = 5;
end

axes(ax);
cla(ax);

C = size(Xz,1);
% maxSensors = min(opts.maxSensorWaveforms, C);

maxSensors = min(opts.maxSensorWaveforms, C);
if C <= opts.maxSensorWaveforms
    chUse = (1:C)';
else
    score = max(abs(Xz), [], 2);
    [~, ord] = sort(score, 'descend');
    chUse = sort(ord(1:maxSensors));
end

% score = max(abs(Xz), [], 2);
% [~, ord] = sort(score, 'descend');
% chUse = sort(ord(1:maxSensors));

pos = layout.pos(chUse,:);
Xuse = Xz(chUse,:);

ampScale = prctile(abs(Xuse(:)), 98);
if ampScale == 0 || isnan(ampScale)
    ampScale = 1;
end

tNorm = (t - min(t)) ./ (max(t) - min(t));
tNorm = (tNorm - 0.5) * opts.sensorMapTimeScale;

iZero = nearest_idx(t, 0);

hold on;

for ii = 1:numel(chUse)

    x0 = pos(ii,1);
    y0 = pos(ii,2);

    y = Xuse(ii,:);
    y = y - median(y, 'omitnan');
    y = y ./ ampScale;
    y = y * opts.sensorMapAmpScale;

    % waveform
    plot(x0 + tNorm, y0 + y, 'b', 'LineWidth', 0.5);

    % spike-time marker at t = 0
    xCenter = x0 + tNorm(iZero);
    plot([xCenter xCenter], ...
        [y0 - opts.sensorMapAmpScale, y0 + opts.sensorMapAmpScale], ...
        'g', 'LineWidth', 0.5);

    % optional sensor labels
    if opts.sensorMapShowLabels && mod(ii-1, opts.sensorMapLabelEvery) == 0
        if isfield(layout, 'label') && numel(layout.label) >= chUse(ii)
            lab = layout.label{chUse(ii)};
        else
            lab = sprintf('%d', chUse(ii));
        end

        text(x0, y0 + 1.6*opts.sensorMapAmpScale, lab, ...
            'FontSize', opts.sensorMapLabelFontSize, ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom', ...
            'Color','k', ...
            'Interpreter','none');
    end
end

hold off;

axis equal off;
end

function plot_sensor_confidence_overlay_map(ax, t, Xz, layout, probSpike, opts)

if ~isfield(opts, 'sensorMapTimeScale')
    opts.sensorMapTimeScale = 0.12;
end
if ~isfield(opts, 'sensorMapAmpScale')
    opts.sensorMapAmpScale = 0.045;
end
if ~isfield(opts, 'maxSensorWaveforms')
    opts.maxSensorWaveforms = size(Xz,1);
end
if ~isfield(opts, 'confidenceOverlayWinSec')
    opts.confidenceOverlayWinSec = [-0.040 0.080];
end
if ~isfield(opts, 'confidenceOverlayTopN')
    opts.confidenceOverlayTopN = 80;
end
if ~isfield(opts, 'confidenceOverlayBaseColor')
    opts.confidenceOverlayBaseColor = [0.25 0.25 0.25];
end
if ~isfield(opts, 'confidenceOverlayLowColor')
    opts.confidenceOverlayLowColor = [0.00 0.00 0.85];
end
if ~isfield(opts, 'confidenceOverlayHighColor')
    opts.confidenceOverlayHighColor = [0.95 0.00 0.00];
end
if ~isfield(opts, 'sensorMapShowLabels')
    opts.sensorMapShowLabels = true;
end
if ~isfield(opts, 'sensorMapLabelEvery')
    opts.sensorMapLabelEvery = 6;
end
if ~isfield(opts, 'sensorMapLabelFontSize')
    opts.sensorMapLabelFontSize = 5;
end

axes(ax);
cla(ax);

C = size(Xz,1);
maxSensors = min(opts.maxSensorWaveforms, C);
if C <= opts.maxSensorWaveforms
    chUse = (1:C)';
else
    score = max(abs(Xz), [], 2);
    [~, ord] = sort(score, 'descend');
    chUse = sort(ord(1:maxSensors));
end

pos = layout.pos(chUse,:);
Xuse = Xz(chUse,:);

ampScale = prctile(abs(Xuse(:)), 98);
if ampScale == 0 || isnan(ampScale)
    ampScale = 1;
end

tNorm = (t - min(t)) ./ (max(t) - min(t));
tNorm = (tNorm - 0.5) * opts.sensorMapTimeScale;

iZero = nearest_idx(t, 0);
overlayMask = t >= opts.confidenceOverlayWinSec(1) & t <= opts.confidenceOverlayWinSec(2);
if ~any(overlayMask)
    overlayMask = abs(t) <= min(abs(t - t(iZero))) + eps;
end

if ~isfinite(probSpike)
    probSpike = 0.5;
end
probSpike = max(0, min(1, probSpike));
confColor = (1 - probSpike) .* opts.confidenceOverlayLowColor + probSpike .* opts.confidenceOverlayHighColor;

scoreUse = max(abs(Xuse(:, overlayMask)), [], 2);
[~, topOrd] = sort(scoreUse, 'descend');
topN = min(numel(topOrd), opts.confidenceOverlayTopN);
showOverlay = false(numel(chUse),1);
showOverlay(topOrd(1:topN)) = true;

hold on;
for ii = 1:numel(chUse)
    x0 = pos(ii,1);
    y0 = pos(ii,2);

    y = Xuse(ii,:);
    y = y - median(y, 'omitnan');
    y = y ./ ampScale;
    y = y * opts.sensorMapAmpScale;

    plot(x0 + tNorm, y0 + y, 'Color', opts.confidenceOverlayBaseColor, 'LineWidth', 0.35);

    if showOverlay(ii)
        plot(x0 + tNorm(overlayMask), y0 + y(overlayMask), 'Color', confColor, 'LineWidth', 1.0);
    end

    xCenter = x0 + tNorm(iZero);
    plot([xCenter xCenter], [y0 - opts.sensorMapAmpScale, y0 + opts.sensorMapAmpScale], ...
        'Color', [0.10 0.65 0.10], 'LineWidth', 0.35);

    if opts.sensorMapShowLabels && mod(ii-1, opts.sensorMapLabelEvery) == 0
        if isfield(layout, 'label') && numel(layout.label) >= chUse(ii)
            lab = layout.label{chUse(ii)};
        else
            lab = sprintf('%d', chUse(ii));
        end
        text(x0, y0 + 1.6*opts.sensorMapAmpScale, lab, ...
            'FontSize', opts.sensorMapLabelFontSize, ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom', ...
            'Color','k', ...
            'Interpreter','none');
    end
end

text(0.02, 0.02, sprintf('p=%.2f | colored top %d channels | %.0f to %.0f ms', ...
    probSpike, topN, 1000*opts.confidenceOverlayWinSec(1), 1000*opts.confidenceOverlayWinSec(2)), ...
    'Units','normalized', 'FontSize',8, 'Color', confColor, ...
    'FontWeight','bold', 'Interpreter','none');

title(ax, 'Confidence overlay: gray traces, colored event segment', 'Interpreter','none');
hold off;
axis equal off;
end

function chInfo = get_channel_groups(chanLabels)

labels = upper(string(chanLabels));

isMEG = startsWith(labels, "MEG");

% Neuromag convention:
% MEGxxxx1 = magnetometer
% MEGxxxx2/3 = planar gradiometers
isMag  = isMEG & endsWith(labels, "1");
isGrad = isMEG & (endsWith(labels, "2") | endsWith(labels, "3"));

isECG = contains(labels, "ECG");
isEOG = contains(labels, "EOG");

chInfo.megIdx  = find(isMEG);
chInfo.magIdx  = find(isMag);
chInfo.gradIdx = find(isGrad);
chInfo.ecgIdx  = find(isECG);
chInfo.eogIdx  = find(isEOG);
end

function Tfull = add_review_support_scores( ...
    Tfull, eventSampleLocal, dataMat, chanLabels, FsReview, ...
    megModelIdx, layout, mu, sig, opts, spikeTemplate, tSpikeTemplate)

N = height(Tfull);

if nargin < 11
    spikeTemplate = [];
end
if nargin < 12
    tSpikeTemplate = [];
end

if ~isfield(opts, 'spikeTemplateHighCorr')
    opts.spikeTemplateHighCorr = 0.65;
end
if ~isfield(opts, 'spikeTemplateLowCorr')
    opts.spikeTemplateLowCorr = 0.35;
end

useSpikeTemplate = ~isempty(spikeTemplate) && ~isempty(tSpikeTemplate);

spatialClusterScore = nan(N,1);
sharpnessRaw = nan(N,1);
artifactPenalty = nan(N,1);
sharpnessWidthMs = nan(N,1);
singleChannelPenalty = nan(N,1);
ecgCorrScore = nan(N,1);
eogCorrScore = nan(N,1);
regionalityScore = nan(N,1);
bestGfpRegion = strings(N,1);
fieldFocalityScore = nan(N,1);
fieldExtentFrac = nan(N,1);
fieldActiveSensorCount = nan(N,1);
fieldExtentFracHalfMax = nan(N,1);
fieldActiveSensorCountHalfMax = nan(N,1);
topoRegion = repmat({'unknown'}, N, 1);
topoRegionScore = nan(N,1);
topoLaterality = nan(N,1);
topoAP = nan(N,1);
topoActiveSensorCount = nan(N,1);
topoExtentFrac = nan(N,1);
waveKurtosisRaw = nan(N,1);
gfpKurtosisRaw = nan(N,1);
spikeWaveCorr = nan(N,1);
spikeWaveLagMs = nan(N,1);
spikeWaveChan = nan(N,1);
templateSuggestion = repmat({'no-template'}, N, 1);
transientZ = nan(N,1);
transientStrengthScore = nan(N,1);
peakToPeakAmpZ = nan(N,1);
peakToPeakAmpScore = nan(N,1);
sensorSupportCount = nan(N,1);
sensorSupportScore = nan(N,1);
classicTransientScore = nan(N,1);

chInfo = get_channel_groups(chanLabels);

nPre  = round(abs(opts.reviewWinSec(1)) * FsReview);
nPost = round(abs(opts.reviewWinSec(2)) * FsReview);

fprintf('Computing review-support scores for %d candidates...\n', N);

progressEvery = max(1, ceil(max(1, N) ./ 50));
for ii = 1:N
    if ii == 1 || ii == N || mod(ii-1, progressEvery) == 0
        fraction = 0.75 + 0.13 .* double(ii-1) ./ max(1, double(N));
        report_review_startup_progress(opts, fraction, ...
            sprintf('Computing review-support scores: %d/%d...', ii, N));
    end

    c = eventSampleLocal(ii);
    idx = (c-nPre):(c+nPost);

    if min(idx) < 1 || max(idx) > size(dataMat,2)
        continue;
    end

    t = ((idx(:) - c) ./ FsReview)';
    XmegRaw = single(dataMat(megModelIdx, idx));

    if numel(mu) == size(XmegRaw,1)
        XmegZ = bsxfun(@rdivide, bsxfun(@minus, XmegRaw, mu), sig);
    else
        XmegZ = robust_display_scale(XmegRaw, 'per_channel', 98, [], 1.0);
    end

    gfp = sqrt(mean(XmegZ.^2, 1));
    [regionGfp, regionNames] = compute_regional_gfp(XmegZ, layout);

    peakMask = t >= opts.peakSearchSec(1) & t <= opts.peakSearchSec(2);
    if any(peakMask)
        peakIdxAll = find(peakMask);
        [~, iLocal] = max(gfp(peakIdxAll));
        iPeak = peakIdxAll(iLocal);
    else
        iPeak = nearest_idx(t, 0);
    end

    amp = abs(XmegZ(:, iPeak));
    spatialClusterScore(ii) = compute_spatial_cluster_score(amp, layout, opts);
    % Preserve the legacy half-maximum focality score used by the GUI
    % filter. The displayed Extent and Nact use the Step12-compatible
    % baseline-Z>=3 definition calculated separately below.
    [fieldFocalityScore(ii), fieldExtentFracHalfMax(ii), ...
        fieldActiveSensorCountHalfMax(ii)] = ...
        compute_field_focality_score(amp);
    [fieldExtentFrac(ii), fieldActiveSensorCount(ii)] = ...
        compute_field_extent_z3(XmegZ, iPeak, t);
    signedAmp = double(XmegZ(:, iPeak));
    [topoRegion{ii}, topoRegionScore(ii), topoLaterality(ii), topoAP(ii), topoActiveSensorCount(ii), topoExtentFrac(ii)] = classify_signed_topomap_region(signedAmp, layout, opts);
    [sharpnessRaw(ii), sharpnessWidthMs(ii)] = compute_sharpness_raw(gfp, iPeak, FsReview);
    [waveKurtosisRaw(ii), gfpKurtosisRaw(ii)] = compute_kurtosis_raw(XmegZ, gfp, iPeak, t);
    [artifactPenalty(ii), singleChannelPenalty(ii), ecgCorrScore(ii), eogCorrScore(ii)] = compute_artifact_penalty(XmegZ, gfp, iPeak, dataMat, idx, chInfo);
    [bestGfpRegion(ii), regionalityScore(ii)] = summarize_regional_gfp(regionGfp, regionNames, peakMask);
    [transientZ(ii), transientStrengthScore(ii), peakToPeakAmpZ(ii), peakToPeakAmpScore(ii), ...
        sensorSupportCount(ii), sensorSupportScore(ii), classicTransientScore(ii)] = ...
        compute_classic_transient_metrics(XmegZ, gfp, iPeak, t, FsReview, opts);

    if useSpikeTemplate
        [rBest, lagMs, chBest] = score_spike_wave_template( ...
            XmegZ, t, spikeTemplate, tSpikeTemplate);

        spikeWaveCorr(ii) = rBest;
        spikeWaveLagMs(ii) = lagMs;
        spikeWaveChan(ii) = chBest;

        if isfinite(rBest) && rBest >= opts.spikeTemplateHighCorr
            templateSuggestion{ii} = 'spike-like';
        elseif isfinite(rBest) && rBest <= opts.spikeTemplateLowCorr
            templateSuggestion{ii} = 'weak-match';
        elseif isfinite(rBest)
            templateSuggestion{ii} = 'uncertain';
        end
    end
end

Tfull.spatialClusterScore = spatialClusterScore;
Tfull.sharpnessScore = normalize_score_01(sharpnessRaw);
Tfull.waveKurtosisRaw = waveKurtosisRaw;
Tfull.gfpKurtosisRaw = gfpKurtosisRaw;
Tfull.kurtosisScore = normalize_score_01(max(waveKurtosisRaw, gfpKurtosisRaw));
Tfull.sharpnessWidthMs = sharpnessWidthMs;
Tfull.bestGfpRegion = cellstr(bestGfpRegion);
Tfull.regionalityScore = max(0, min(1, regionalityScore));
Tfull.fieldFocalityScore = max(0, min(1, fieldFocalityScore));
Tfull.fieldExtentFrac = fieldExtentFrac;
Tfull.fieldActiveSensorCount = fieldActiveSensorCount;
Tfull.fieldExtentFracHalfMax = fieldExtentFracHalfMax;
Tfull.fieldActiveSensorCountHalfMax = fieldActiveSensorCountHalfMax;
Tfull.topoRegion = topoRegion;
Tfull.topoRegionScore = max(0, min(1, topoRegionScore));
Tfull.topoLaterality = topoLaterality;
Tfull.topoAP = topoAP;
Tfull.topoActiveSensorCount = topoActiveSensorCount;
Tfull.topoExtentFrac = topoExtentFrac;
Tfull.artifactPenalty = max(0, min(1, artifactPenalty));
Tfull.singleChannelPenalty = max(0, min(1, singleChannelPenalty));
Tfull.ecgCorrScore = max(0, min(1, ecgCorrScore));
Tfull.eogCorrScore = max(0, min(1, eogCorrScore));
Tfull.spikeWaveCorr = spikeWaveCorr;
Tfull.spikeWaveLagMs = spikeWaveLagMs;
Tfull.spikeWaveChan = spikeWaveChan;
Tfull.templateSuggestion = templateSuggestion;
Tfull.transientZ = transientZ;
Tfull.transientStrengthScore = max(0, min(1, transientStrengthScore));
Tfull.peakToPeakAmpZ = peakToPeakAmpZ;
Tfull.peakToPeakAmpScore = max(0, min(1, peakToPeakAmpScore));
Tfull.sensorSupportCount = sensorSupportCount;
Tfull.sensorSupportScore = max(0, min(1, sensorSupportScore));
Tfull.classicTransientScore = max(0, min(1, classicTransientScore));

modelProb = nan(N,1);
if ismember('probSpike', Tfull.Properties.VariableNames)
    modelProb = Tfull.probSpike;
end

Tfull.spikeScore = compute_spike_likeness_score( ...
    Tfull.sharpnessScore, Tfull.spatialClusterScore, Tfull.regionalityScore, Tfull.sharpnessWidthMs);
Tfull.artifactScore = compute_artifact_likeness_score( ...
    Tfull.artifactPenalty, Tfull.singleChannelPenalty, Tfull.ecgCorrScore, Tfull.eogCorrScore);
Tfull.reviewAidScore = compute_review_aid_score( ...
    modelProb, Tfull.spatialClusterScore, Tfull.sharpnessScore, Tfull.artifactPenalty, Tfull.fieldFocalityScore, Tfull.kurtosisScore);
extraScores = struct( ...
    'templateScore', Tfull.spikeWaveCorr, ...
    'focalityScore', Tfull.fieldFocalityScore, ...
    'aidScore', Tfull.reviewAidScore, ...
    'classicScore', Tfull.classicTransientScore, ...
    'transientScore', Tfull.transientStrengthScore, ...
    'extentScore', Tfull.fieldExtentFrac);
[Tfull.pseudoLabel, Tfull.feedbackWeight] = assign_automatic_feedback_labels( ...
    modelProb, Tfull.spikeScore, Tfull.artifactScore, Tfull.reviewLabel, opts, extraScores);
[Tfull.autoSpikeOutlierScore, Tfull.isAutoSpikeOutlier] = compute_auto_spike_outlier_score(Tfull, Tfull.pseudoLabel);
Tfull.autoSpikeUseProb = repmat(logical(opts.autoSpikeUseProb), height(Tfull), 1);
Tfull.autoSpikeProbMin = repmat(double(opts.autoSpikeProbMin), height(Tfull), 1);
Tfull.autoSpikeUseScore = repmat(logical(opts.autoSpikeUseScore), height(Tfull), 1);
Tfull.autoSpikeScoreMin = repmat(double(opts.autoSpikeScoreMin), height(Tfull), 1);
Tfull.autoSpikeUseArtifact = repmat(logical(opts.autoSpikeUseArtifact), height(Tfull), 1);
Tfull.autoSpikeArtifactMax = repmat(double(opts.autoSpikeArtifactMax), height(Tfull), 1);
Tfull.autoSpikeUseTemplate = repmat(logical(opts.autoSpikeUseTemplate), height(Tfull), 1);
Tfull.autoSpikeTemplateMin = repmat(double(opts.autoSpikeTemplateMin), height(Tfull), 1);
Tfull.autoSpikeUseFocality = repmat(logical(opts.autoSpikeUseFocality), height(Tfull), 1);
Tfull.autoSpikeFocalityMin = repmat(double(opts.autoSpikeFocalityMin), height(Tfull), 1);
Tfull.autoSpikeUseAid = repmat(logical(opts.autoSpikeUseAid), height(Tfull), 1);
Tfull.autoSpikeAidMin = repmat(double(opts.autoSpikeAidMin), height(Tfull), 1);
Tfull.autoSpikeUseClassic = repmat(logical(opts.autoSpikeUseClassic), height(Tfull), 1);
Tfull.autoSpikeClassicMin = repmat(double(opts.autoSpikeClassicMin), height(Tfull), 1);
Tfull.autoSpikeUseTransient = repmat(logical(opts.autoSpikeUseTransient), height(Tfull), 1);
Tfull.autoSpikeTransientMin = repmat(double(opts.autoSpikeTransientMin), height(Tfull), 1);
Tfull.autoSpikeUseExtent = repmat(logical(opts.autoSpikeUseExtent), height(Tfull), 1);
Tfull.autoSpikeExtentMax = repmat(double(opts.autoSpikeExtentMax), height(Tfull), 1);
Tfull.reviewFlags = cellstr(make_review_flags( ...
    Tfull.spatialClusterScore, Tfull.sharpnessScore, Tfull.sharpnessWidthMs, ...
    Tfull.artifactPenalty, Tfull.singleChannelPenalty, Tfull.ecgCorrScore, Tfull.eogCorrScore));

fprintf('Review-support scores added: spatialClusterScore, sharpnessScore, sharpnessWidthMs, artifactPenalty, spikeScore, artifactScore, pseudoLabel, feedbackWeight, reviewAidScore, reviewFlags, spikeWaveCorr, templateSuggestion, fieldFocalityScore, kurtosisScore, topoRegion, transientStrengthScore, peakToPeakAmpScore, sensorSupportScore, classicTransientScore.\n');
end

function [gfpPlot, gfpName] = select_gfp_trace(gfpGlobal, regionGfp, regionNames, gfpDisplayType)

gfpPlot = gfpGlobal;
gfpName = 'Global';

if nargin < 4 || isempty(gfpDisplayType)
    return;
end

requestedName = char(string(gfpDisplayType));
if strcmpi(requestedName, 'Global')
    return;
end

if isempty(regionGfp) || isempty(regionNames)
    return;
end

regionNameCell = cellstr(regionNames(:));
regionIdx = find(strcmpi(regionNameCell, requestedName), 1, 'first');

if isempty(regionIdx) || regionIdx > size(regionGfp,1)
    return;
end

candidateGfp = regionGfp(regionIdx,:);
if isempty(candidateGfp) || all(~isfinite(candidateGfp))
    return;
end

gfpPlot = candidateGfp;
gfpName = regionNameCell{regionIdx};
end

function [regionGfp, regionNames] = compute_regional_gfp(XmegZ, layout)

regionNames = ["Left"; "Right"; "Anterior"; "Posterior"];
regionGfp = nan(numel(regionNames), size(XmegZ,2));

if isempty(XmegZ) || isempty(layout) || ~isfield(layout, 'pos')
    return;
end

pos = layout.pos;
if size(pos,1) ~= size(XmegZ,1) || size(pos,2) < 2
    return;
end

valid = all(isfinite(pos), 2);
if sum(valid) < 4
    return;
end

x0 = median(pos(valid,1), 'omitnan');
y0 = median(pos(valid,2), 'omitnan');

masks = { ...
    valid & pos(:,1) <= x0, ...
    valid & pos(:,1) >  x0, ...
    valid & pos(:,2) >= y0, ...
    valid & pos(:,2) <  y0};

for rr = 1:numel(masks)
    idx = find(masks{rr});
    if numel(idx) >= 2
        regionGfp(rr,:) = sqrt(mean(XmegZ(idx,:).^2, 1, 'omitnan'));
    end
end
end

function [bestRegion, regionalityScore] = summarize_regional_gfp(regionGfp, regionNames, peakMask)

bestRegion = "";
regionalityScore = NaN;

if isempty(regionGfp) || isempty(regionNames)
    return;
end

if nargin < 3 || isempty(peakMask) || ~any(peakMask)
    peakMask = true(1, size(regionGfp,2));
end

regionPeak = max(regionGfp(:, peakMask), [], 2, 'omitnan');
if isempty(regionPeak) || all(~isfinite(regionPeak))
    return;
end

[bestVal, bestIdx] = max(regionPeak);
if isempty(bestIdx) || ~isfinite(bestVal)
    return;
end

bestRegion = regionNames(bestIdx);
regionalityScore = bestVal ./ (sum(regionPeak, 'omitnan') + eps);
regionalityScore = max(0, min(1, regionalityScore));
end
function [region, regionScore, laterality, apScore, activeCount, extentFrac] = classify_signed_topomap_region(signedAmp, layout, opts)

region = 'unknown';
regionScore = NaN;
laterality = NaN;
apScore = NaN;
activeCount = NaN;
extentFrac = NaN;

if isempty(signedAmp) || isempty(layout) || ~isfield(layout, 'pos')
    return;
end

amp = abs(double(signedAmp(:)));
pos = layout.pos;

if size(pos,1) ~= numel(amp) || size(pos,2) < 2
    return;
end

valid = isfinite(amp) & all(isfinite(pos(:,1:2)), 2);
if sum(valid) < 8
    return;
end

ampValid = amp(valid);
maxAmp = max(ampValid);
if ~isfinite(maxAmp) || maxAmp <= 0
    return;
end

if ~isfield(opts, 'topoClusterActivePrctile')
    opts.topoClusterActivePrctile = 85;
end
if ~isfield(opts, 'topoClusterMinFracPeak')
    opts.topoClusterMinFracPeak = 0.40;
end
if ~isfield(opts, 'topoClusterMinActiveSensors')
    opts.topoClusterMinActiveSensors = 4;
end
if ~isfield(opts, 'topoClusterMaxExtentFrac')
    opts.topoClusterMaxExtentFrac = 0.45;
end
if ~isfield(opts, 'topoClusterMinDominance')
    opts.topoClusterMinDominance = 0.18;
end

thr = max(prctile(ampValid, opts.topoClusterActivePrctile), opts.topoClusterMinFracPeak .* maxAmp);
active = valid & amp >= thr;

if sum(active) < opts.topoClusterMinActiveSensors
    validIdx = find(valid);
    [~, ord] = sort(ampValid, 'descend');
    keepN = min(opts.topoClusterMinActiveSensors, numel(ord));
    active = false(size(amp));
    active(validIdx(ord(1:keepN))) = true;
end

activeCount = sum(active);
extentFrac = activeCount ./ sum(valid);

if activeCount < opts.topoClusterMinActiveSensors || extentFrac > opts.topoClusterMaxExtentFrac
    regionScore = 0;
    return;
end

w = amp(active);
posA = pos(active,1:2);
if sum(w) <= 0 || all(~isfinite(w))
    regionScore = 0;
    return;
end

x0 = median(pos(valid,1), 'omitnan');
y0 = median(pos(valid,2), 'omitnan');

leftMass = sum(w(posA(:,1) <= x0), 'omitnan');
rightMass = sum(w(posA(:,1) > x0), 'omitnan');
antMass = sum(w(posA(:,2) >= y0), 'omitnan');
postMass = sum(w(posA(:,2) < y0), 'omitnan');

laterality = (rightMass - leftMass) ./ (rightMass + leftMass + eps);
apScore = (antMass - postMass) ./ (antMass + postMass + eps);

latDom = abs(laterality);
apDom = abs(apScore);
regionScore = max(latDom, apDom);

if ~isfinite(regionScore) || regionScore < opts.topoClusterMinDominance
    region = 'unknown';
    return;
end

if latDom >= apDom
    if laterality < 0
        region = 'left';
    else
        region = 'right';
    end
else
    if apScore >= 0
        region = 'anterior';
    else
        region = 'posterior';
    end
end

regionScore = max(0, min(1, regionScore));
end

function [focalityScore, extentFrac, activeCount] = compute_field_focality_score(amp)

focalityScore = NaN;
extentFrac = NaN;
activeCount = NaN;

amp = abs(double(amp(:)));
amp = amp(isfinite(amp));

if isempty(amp)
    return;
end

maxAmp = max(amp);
if maxAmp <= 0 || ~isfinite(maxAmp)
    focalityScore = 0;
    extentFrac = 0;
    activeCount = 0;
    return;
end

activeCount = sum(amp >= 0.50 * maxAmp);
extentFrac = activeCount ./ numel(amp);

% Spike-like fields are regional: not single-channel-only, not whole-head/global.
if extentFrac < 0.02
    focalityScore = 0.0;
elseif extentFrac <= 0.15
    focalityScore = 1.0;
elseif extentFrac <= 0.35
    focalityScore = 1.0 - (extentFrac - 0.15) ./ 0.20;
else
    focalityScore = 0.0;
end

focalityScore = max(0, min(1, focalityScore));
end

function [extentFrac, activeCount] = compute_field_extent_z3(XmegZ, iPeak, t)
% Step12-compatible sensor-space field extent.
% A sensor is active when its peak is at least three robust baseline
% standard deviations from that sensor's baseline. Baseline samples are
% outside the central -200 to +200 ms interval.

extentFrac = NaN;
activeCount = NaN;

if isempty(XmegZ) || isempty(t) || iPeak < 1 || ...
        iPeak > size(XmegZ,2)
    return;
end

baseMask = t < -0.20 | t > 0.20;
if nnz(baseMask) < 5
    return;
end

Xbase = double(XmegZ(:,baseMask));
channelMedian = median(Xbase,2,'omitnan');
channelNoise = 1.4826 .* median(abs(bsxfun(@minus, ...
    Xbase,channelMedian)),2,'omitnan');
fallbackNoise = std(Xbase,0,2,'omitnan');
badNoise = ~isfinite(channelNoise) | channelNoise <= 0;
channelNoise(badNoise) = fallbackNoise(badNoise);
channelNoise(~isfinite(channelNoise) | channelNoise <= 0) = eps;

peakZ = abs((double(XmegZ(:,iPeak))-channelMedian) ./ channelNoise);
peakZ(~isfinite(peakZ)) = 0;
activeCount = sum(peakZ >= 3);
extentFrac = activeCount ./ max(1,size(XmegZ,1));
end

function score = compute_spatial_cluster_score(amp, layout, opts)

score = NaN;

if isempty(amp) || isempty(layout) || ~isfield(layout, 'pos')
    return;
end

pos = layout.pos;
if size(pos,1) ~= numel(amp) || size(pos,2) < 2
    return;
end

valid = all(isfinite(pos), 2) & isfinite(amp(:));
if sum(valid) < 4
    return;
end

amp = amp(valid);
pos = pos(valid,:);

if ~isfield(opts, 'spatialClusterActivePrctile')
    opts.spatialClusterActivePrctile = 90;
end

if ~isfield(opts, 'spatialClusterNeighborRadius')
    opts.spatialClusterNeighborRadius = 0.25;
end

thr = prctile(amp, opts.spatialClusterActivePrctile);
active = find(amp >= thr);

if numel(active) < 4
    [~, ord] = sort(amp, 'descend');
    active = ord(1:min(4, numel(ord)));
end

p = pos(active,:);
n = size(p,1);
if n < 2
    score = 0;
    return;
end

Dx = bsxfun(@minus, p(:,1), p(:,1)');
Dy = bsxfun(@minus, p(:,2), p(:,2)');
D = sqrt(Dx.^2 + Dy.^2);
D(1:n+1:end) = Inf;

nearest = min(D, [], 2);
neighborScore = mean(nearest <= opts.spatialClusterNeighborRadius);
densityScore = sum(D(:) <= 1.4 * opts.spatialClusterNeighborRadius) ./ max(1, n*(n-1));
densityScore = min(1, densityScore / 0.25);

score = 0.75 * neighborScore + 0.25 * densityScore;
score = max(0, min(1, score));
end

function [waveK, gfpK] = compute_kurtosis_raw(XmegZ, gfp, iPeak, t)

waveK = NaN;
gfpK = NaN;

if isempty(XmegZ) || isempty(gfp) || isempty(t) || iPeak < 1 || iPeak > size(XmegZ,2)
    return;
end

win = [-0.08 0.12];
mask = t >= win(1) & t <= win(2);
if nnz(mask) < 5
    mask = true(size(t));
end

[~, chPeak] = max(abs(XmegZ(:, iPeak)));
w = double(XmegZ(chPeak, mask));
g = double(gfp(mask));

waveK = safe_kurtosis_excess(w);
gfpK = safe_kurtosis_excess(g);
end

function k = safe_kurtosis_excess(x)

x = double(x(:));
x = x(isfinite(x));

if numel(x) < 5
    k = NaN;
    return;
end

x = x - mean(x);
s = std(x);
if s <= 0 || ~isfinite(s)
    k = 0;
    return;
end

z = x ./ s;
k = mean(z.^4) - 3;
k = max(0, k);
end

function [raw, widthMs] = compute_sharpness_raw(gfp, iPeak, Fs)

g = double(gfp(:));
raw = NaN;
widthMs = NaN;

if isempty(g) || iPeak < 1 || iPeak > numel(g)
    return;
end

baseline = median(g, 'omitnan');
noiseVal = median(abs(g - baseline), 'omitnan');
if noiseVal <= 0 || isnan(noiseVal)
    noiseVal = eps;
end

prominence = g(iPeak) - baseline;
if prominence <= 0 || isnan(prominence)
    raw = 0;
    return;
end

halfLevel = baseline + 0.5 * prominence;
left = iPeak;
while left > 1 && g(left-1) >= halfLevel
    left = left - 1;
end

right = iPeak;
while right < numel(g) && g(right+1) >= halfLevel
    right = right + 1;
end

widthSec = max((right - left + 1) / Fs, 1 / Fs);
widthMs = 1000 * widthSec;
raw = (prominence / noiseVal) / widthSec;
end


function [transientZ, transientScore, p2pZ, p2pScore, supportCount, supportScore, classicScore] = compute_classic_transient_metrics(XmegZ, gfp, iPeak, t, Fs, opts)

transientZ = NaN;
transientScore = NaN;
p2pZ = NaN;
p2pScore = NaN;
supportCount = NaN;
supportScore = NaN;
classicScore = NaN;

if isempty(XmegZ) || isempty(gfp) || isempty(t) || iPeak < 1 || iPeak > size(XmegZ,2)
    return;
end

if ~isfield(opts, 'classicMetricEventWinSec') || isempty(opts.classicMetricEventWinSec)
    opts.classicMetricEventWinSec = [-0.08 0.08];
end
if ~isfield(opts, 'classicMetricBaselineGapSec') || isempty(opts.classicMetricBaselineGapSec)
    opts.classicMetricBaselineGapSec = [-0.20 0.20];
end
if ~isfield(opts, 'classicTransientZLow') || isempty(opts.classicTransientZLow)
    opts.classicTransientZLow = 3;
end
if ~isfield(opts, 'classicTransientZHigh') || isempty(opts.classicTransientZHigh)
    opts.classicTransientZHigh = 8;
end
if ~isfield(opts, 'classicP2PZLow') || isempty(opts.classicP2PZLow)
    opts.classicP2PZLow = 4;
end
if ~isfield(opts, 'classicP2PZHigh') || isempty(opts.classicP2PZHigh)
    opts.classicP2PZHigh = 12;
end
if ~isfield(opts, 'classicSupportZMin') || isempty(opts.classicSupportZMin)
    opts.classicSupportZMin = 3;
end
if ~isfield(opts, 'classicSupportGoodN') || isempty(opts.classicSupportGoodN)
    opts.classicSupportGoodN = 12;
end
if ~isfield(opts, 'classicSupportBroadFrac') || isempty(opts.classicSupportBroadFrac)
    opts.classicSupportBroadFrac = 0.35;
end

eventMask = t >= opts.classicMetricEventWinSec(1) & t <= opts.classicMetricEventWinSec(2);
if nnz(eventMask) < max(3, round(0.03 * Fs))
    eventMask = abs(t) <= 0.10;
end
baseMask = t < opts.classicMetricBaselineGapSec(1) | t > opts.classicMetricBaselineGapSec(2);
if nnz(baseMask) < 10
    baseMask = ~eventMask;
end
if nnz(baseMask) < 5 || ~any(eventMask)
    return;
end

g = double(gfp(:));
gBase = g(baseMask(:));
gBase = gBase(isfinite(gBase));
if numel(gBase) < 5
    return;
end
base = median(gBase, 'omitnan');
noiseVal = 1.4826 * median(abs(gBase - base), 'omitnan');
if ~isfinite(noiseVal) || noiseVal <= 0
    noiseVal = std(gBase, 0, 'omitnan');
end
if ~isfinite(noiseVal) || noiseVal <= 0
    noiseVal = eps;
end
transientZ = (g(iPeak) - base) ./ noiseVal;
transientScore = score_from_range(transientZ, opts.classicTransientZLow, opts.classicTransientZHigh);

[~, chPeak] = max(abs(XmegZ(:, iPeak)));
wEvent = double(XmegZ(chPeak, eventMask));
wBase = double(XmegZ(chPeak, baseMask));
wEvent = wEvent(isfinite(wEvent));
wBase = wBase(isfinite(wBase));
if numel(wEvent) >= 3 && numel(wBase) >= 5
    p2p = max(wEvent) - min(wEvent);
    wMed = median(wBase, 'omitnan');
    wNoise = 1.4826 * median(abs(wBase - wMed), 'omitnan');
    if ~isfinite(wNoise) || wNoise <= 0
        wNoise = std(wBase, 0, 'omitnan');
    end
    if ~isfinite(wNoise) || wNoise <= 0
        wNoise = eps;
    end
    p2pZ = p2p ./ wNoise;
    p2pScore = score_from_range(p2pZ, opts.classicP2PZLow, opts.classicP2PZHigh);
end

Xbase = double(XmegZ(:, baseMask));
if size(Xbase,2) >= 5
    medCh = median(Xbase, 2, 'omitnan');
    noiseCh = 1.4826 * median(abs(bsxfun(@minus, Xbase, medCh)), 2, 'omitnan');
    fallback = std(Xbase, 0, 2, 'omitnan');
    bad = ~isfinite(noiseCh) | noiseCh <= 0;
    noiseCh(bad) = fallback(bad);
    noiseCh(~isfinite(noiseCh) | noiseCh <= 0) = eps;
    peakZ = abs((double(XmegZ(:, iPeak)) - medCh) ./ noiseCh);
    peakZ = peakZ(isfinite(peakZ));
    supportCount = sum(peakZ >= opts.classicSupportZMin);
    supportScore = min(1, supportCount ./ opts.classicSupportGoodN);
    supportFrac = supportCount ./ max(1, size(XmegZ,1));
    if supportFrac > opts.classicSupportBroadFrac
        broadPenalty = max(0, 1 - (supportFrac - opts.classicSupportBroadFrac) ./ max(eps, 1 - opts.classicSupportBroadFrac));
        supportScore = supportScore .* broadPenalty;
    end
end

vals = [transientScore, p2pScore, supportScore];
w = [0.45, 0.30, 0.25];
valid = isfinite(vals);
if any(valid)
    classicScore = sum(vals(valid) .* w(valid)) ./ sum(w(valid));
    classicScore = max(0, min(1, classicScore));
end
end

function y = score_from_range(x, lowVal, highVal)
y = NaN;
if ~isfinite(x) || ~isfinite(lowVal) || ~isfinite(highVal) || highVal <= lowVal
    return;
end
y = (x - lowVal) ./ (highVal - lowVal);
y = max(0, min(1, y));
end
function [penalty, singleChannelPenalty, ecgScore, eogScore] = compute_artifact_penalty(XmegZ, gfp, iPeak, dataMat, idx, chInfo)

amp = abs(XmegZ(:, iPeak));
ampSum = sum(amp) + eps;
nEff = (ampSum .^ 2) ./ (sum(amp .^ 2) + eps);
singleChannelPenalty = 1 - min(nEff / 20, 1);

ecgScore = aux_corr_score(dataMat, chInfo.ecgIdx, idx, gfp);
eogScore = aux_corr_score(dataMat, chInfo.eogIdx, idx, gfp);

scores = [singleChannelPenalty, ecgScore, eogScore];
weights = [0.60, 0.25, 0.15];
valid = isfinite(scores);

if ~any(valid)
    penalty = NaN;
else
    penalty = sum(scores(valid) .* weights(valid)) ./ sum(weights(valid));
    penalty = max(0, min(1, penalty));
end
end

function score = aux_corr_score(dataMat, auxIdx, idx, gfp)

score = NaN;

if isempty(auxIdx)
    return;
end

auxIdx = auxIdx(:);
auxIdx = auxIdx(auxIdx >= 1 & auxIdx <= size(dataMat,1));
if isempty(auxIdx)
    return;
end

Xaux = single(dataMat(auxIdx, idx));
Xaux = robust_display_scale(Xaux, 'per_channel', 98, [], 1.0);

cVals = nan(size(Xaux,1),1);
for kk = 1:size(Xaux,1)
    cVals(kk) = safe_abs_corr(gfp(:), double(Xaux(kk,:))');
end

score = max(cVals, [], 'omitnan');
if isempty(score) || isnan(score)
    score = NaN;
else
    score = max(0, min(1, score));
end
end

function c = safe_abs_corr(x, y)

x = double(x(:));
y = double(y(:));
valid = isfinite(x) & isfinite(y);

if sum(valid) < 3
    c = NaN;
    return;
end

x = x(valid) - mean(x(valid));
y = y(valid) - mean(y(valid));
den = sqrt(sum(x.^2) * sum(y.^2));

if den <= 0
    c = NaN;
else
    c = abs(sum(x .* y) / den);
end
end

function spikeScore = compute_spike_likeness_score(sharpScore, spatialScore, regionalityScore, widthMs)

N = numel(sharpScore);
spikeScore = nan(N,1);

widthScore = nan(N,1);
for ii = 1:N
    if isfinite(widthMs(ii))
        if widthMs(ii) >= 20 && widthMs(ii) <= 90
            widthScore(ii) = 1.0;
        elseif widthMs(ii) > 90 && widthMs(ii) <= 150
            widthScore(ii) = 1.0 - (widthMs(ii) - 90) ./ 60;
        elseif widthMs(ii) < 20 && widthMs(ii) >= 5
            widthScore(ii) = (widthMs(ii) - 5) ./ 15;
        else
            widthScore(ii) = 0.0;
        end
        widthScore(ii) = max(0, min(1, widthScore(ii)));
    end
end

for ii = 1:N
    vals = [sharpScore(ii), spatialScore(ii), regionalityScore(ii), widthScore(ii)];
    w = [0.35, 0.30, 0.20, 0.15];
    valid = isfinite(vals);
    if any(valid)
        spikeScore(ii) = sum(vals(valid) .* w(valid)) ./ sum(w(valid));
        spikeScore(ii) = max(0, min(1, spikeScore(ii)));
    end
end
end

function artifactScore = compute_artifact_likeness_score(artifactPenalty, singleChannelPenalty, ecgCorrScore, eogCorrScore)

N = numel(artifactPenalty);
artifactScore = nan(N,1);

for ii = 1:N
    vals = [artifactPenalty(ii), singleChannelPenalty(ii), ecgCorrScore(ii), eogCorrScore(ii)];
    valid = isfinite(vals);
    if any(valid)
        artifactScore(ii) = max(vals(valid));
        artifactScore(ii) = max(0, min(1, artifactScore(ii)));
    end
end
end

function [pseudoLabel, feedbackWeight] = assign_automatic_feedback_labels(modelProb, spikeScore, artifactScore, reviewLabel, criteria, extraScores)

if nargin < 5 || isempty(criteria)
    criteria = struct();
end
if nargin < 6 || isempty(extraScores)
    extraScores = struct();
end
if ~isfield(criteria, 'autoSpikeUseProb') || isempty(criteria.autoSpikeUseProb)
    criteria.autoSpikeUseProb = true;
end
if ~isfield(criteria, 'autoSpikeProbMin') || isempty(criteria.autoSpikeProbMin)
    criteria.autoSpikeProbMin = 0.80;
end
if ~isfield(criteria, 'autoSpikeScoreMin') || isempty(criteria.autoSpikeScoreMin)
    criteria.autoSpikeScoreMin = 0.70;
end
if ~isfield(criteria, 'autoSpikeUseScore') || isempty(criteria.autoSpikeUseScore)
    criteria.autoSpikeUseScore = false;
end
if ~isfield(criteria, 'autoSpikeArtifactMax') || isempty(criteria.autoSpikeArtifactMax)
    criteria.autoSpikeArtifactMax = 0.30;
end
if ~isfield(criteria, 'autoSpikeUseArtifact') || isempty(criteria.autoSpikeUseArtifact)
    criteria.autoSpikeUseArtifact = false;
end
if ~isfield(criteria, 'autoSpikeUseTemplate') || isempty(criteria.autoSpikeUseTemplate)
    criteria.autoSpikeUseTemplate = false;
end
if ~isfield(criteria, 'autoSpikeTemplateMin') || isempty(criteria.autoSpikeTemplateMin)
    criteria.autoSpikeTemplateMin = 0.60;
end
if ~isfield(criteria, 'autoSpikeUseFocality') || isempty(criteria.autoSpikeUseFocality)
    criteria.autoSpikeUseFocality = false;
end
if ~isfield(criteria, 'autoSpikeFocalityMin') || isempty(criteria.autoSpikeFocalityMin)
    criteria.autoSpikeFocalityMin = 0.40;
end
if ~isfield(criteria, 'autoSpikeUseAid') || isempty(criteria.autoSpikeUseAid)
    criteria.autoSpikeUseAid = false;
end
if ~isfield(criteria, 'autoSpikeAidMin') || isempty(criteria.autoSpikeAidMin)
    criteria.autoSpikeAidMin = 0.70;
end
if ~isfield(criteria, 'autoSpikeUseClassic') || isempty(criteria.autoSpikeUseClassic)
    criteria.autoSpikeUseClassic = false;
end
if ~isfield(criteria, 'autoSpikeClassicMin') || isempty(criteria.autoSpikeClassicMin)
    criteria.autoSpikeClassicMin = 0.60;
end
if ~isfield(criteria, 'autoSpikeUseTransient') || isempty(criteria.autoSpikeUseTransient)
    criteria.autoSpikeUseTransient = false;
end
if ~isfield(criteria, 'autoSpikeTransientMin') || isempty(criteria.autoSpikeTransientMin)
    criteria.autoSpikeTransientMin = 0.60;
end
if ~isfield(criteria, 'autoSpikeUseExtent') || isempty(criteria.autoSpikeUseExtent)
    criteria.autoSpikeUseExtent = false;
end
if ~isfield(criteria, 'autoSpikeExtentMax') || isempty(criteria.autoSpikeExtentMax)
    criteria.autoSpikeExtentMax = 0.35;
end
if ~isfield(criteria, 'hardFpProbMin') || isempty(criteria.hardFpProbMin)
    criteria.hardFpProbMin = 0.70;
end
if ~isfield(criteria, 'hardFpSpikeMax') || isempty(criteria.hardFpSpikeMax)
    criteria.hardFpSpikeMax = 0.35;
end
if ~isfield(criteria, 'hardFpArtifactMin') || isempty(criteria.hardFpArtifactMin)
    criteria.hardFpArtifactMin = 0.60;
end
if ~isfield(criteria, 'autoNoProbMax') || isempty(criteria.autoNoProbMax)
    criteria.autoNoProbMax = 0.10;
end
if ~isfield(criteria, 'autoNoSpikeMax') || isempty(criteria.autoNoSpikeMax)
    criteria.autoNoSpikeMax = 0.30;
end

N = numel(modelProb);
templateScore = get_optional_auto_score(extraScores, 'templateScore', N);
focalityScore = get_optional_auto_score(extraScores, 'focalityScore', N);
aidScore = get_optional_auto_score(extraScores, 'aidScore', N);
classicScore = get_optional_auto_score(extraScores, 'classicScore', N);
transientOnlyScore = get_optional_auto_score(extraScores, 'transientScore', N);
extentScore = get_optional_auto_score(extraScores, 'extentScore', N);
pseudoLabel = repmat("review", N, 1);
feedbackWeight = zeros(N,1);

for ii = 1:N
    if nargin >= 4 && numel(reviewLabel) >= ii && isfinite(reviewLabel(ii))
        if reviewLabel(ii) == 1
            pseudoLabel(ii) = "human-spike";
            feedbackWeight(ii) = 1.0;
        elseif reviewLabel(ii) == 0
            pseudoLabel(ii) = "human-no-spike";
            feedbackWeight(ii) = 1.0;
        end
        continue;
    end

    p = modelProb(ii);
    s = spikeScore(ii);
    a = artifactScore(ii);
    t = templateScore(ii);
    f = focalityScore(ii);
    r = aidScore(ii);
    c = classicScore(ii);
    tr = transientOnlyScore(ii);
    e = extentScore(ii);

    autoOk = true;
    if criteria.autoSpikeUseScore
        autoOk = isfinite(s) && s >= criteria.autoSpikeScoreMin;
    end
    if autoOk && criteria.autoSpikeUseArtifact
        autoOk = isfinite(a) && a <= criteria.autoSpikeArtifactMax;
    end
    if autoOk && criteria.autoSpikeUseProb
        autoOk = isfinite(p) && p >= criteria.autoSpikeProbMin;
    end
    if autoOk && criteria.autoSpikeUseTemplate
        autoOk = isfinite(t) && t >= criteria.autoSpikeTemplateMin;
    end
    if autoOk && criteria.autoSpikeUseFocality
        autoOk = isfinite(f) && f >= criteria.autoSpikeFocalityMin;
    end
    if autoOk && criteria.autoSpikeUseAid
        autoOk = isfinite(r) && r >= criteria.autoSpikeAidMin;
    end
    if autoOk && criteria.autoSpikeUseClassic
        autoOk = isfinite(c) && c >= criteria.autoSpikeClassicMin;
    end
    if autoOk && criteria.autoSpikeUseTransient
        autoOk = isfinite(tr) && tr >= criteria.autoSpikeTransientMin;
    end
    if autoOk && criteria.autoSpikeUseExtent
        autoOk = isfinite(e) && e <= criteria.autoSpikeExtentMax;
    end

    if autoOk
        pseudoLabel(ii) = "auto-spike";
        feedbackWeight(ii) = 0.50;
    elseif isfinite(p) && isfinite(s) && isfinite(a) && ...
            p >= criteria.hardFpProbMin && (s <= criteria.hardFpSpikeMax || a >= criteria.hardFpArtifactMin)
        pseudoLabel(ii) = "hard-FP";
        feedbackWeight(ii) = 0.50;
    elseif isfinite(p) && isfinite(s) && p <= criteria.autoNoProbMax && s <= criteria.autoNoSpikeMax
        pseudoLabel(ii) = "auto-no-spike";
        feedbackWeight(ii) = 0.50;
    else
        pseudoLabel(ii) = "review";
        feedbackWeight(ii) = 0.0;
    end
end
end

function x = get_optional_auto_score(extraScores, fieldName, N)
x = nan(N,1);
if isstruct(extraScores) && isfield(extraScores, fieldName)
    vals = double(extraScores.(fieldName));
    vals = vals(:);
    nCopy = min(N, numel(vals));
    if nCopy > 0
        x(1:nCopy) = vals(1:nCopy);
    end
end
end
function aid = compute_review_aid_score(modelProb, spatialScore, sharpScore, artifactPenalty, focalityScore, kurtosisScore)

if nargin < 5 || isempty(focalityScore)
    focalityScore = nan(size(spatialScore));
end
if nargin < 6 || isempty(kurtosisScore)
    kurtosisScore = nan(size(spatialScore));
end

aid = nan(size(spatialScore));
for ii = 1:numel(aid)
    vals = [modelProb(ii), spatialScore(ii), sharpScore(ii), focalityScore(ii), kurtosisScore(ii), 1 - artifactPenalty(ii)];
    w = [0.28, 0.18, 0.18, 0.14, 0.10, 0.12];
    valid = isfinite(vals);
    if any(valid)
        aid(ii) = sum(vals(valid) .* w(valid)) ./ sum(w(valid));
        aid(ii) = max(0, min(1, aid(ii)));
    end
end
end

function flags = make_review_flags(spatialScore, sharpScore, widthMs, artifactPenalty, singleChannelPenalty, ecgCorrScore, eogCorrScore)

N = numel(spatialScore);
flags = strings(N,1);

for ii = 1:N
    f = strings(0,1);

    if isfinite(spatialScore(ii)) && spatialScore(ii) < 0.25
        f(end+1) = "weakSp";
    end

    if isfinite(sharpScore(ii)) && sharpScore(ii) < 0.25
        f(end+1) = "broad";
    end

    if isfinite(widthMs(ii)) && widthMs(ii) > 150
        f(end+1) = "wide";
    end

    if isfinite(singleChannelPenalty(ii)) && singleChannelPenalty(ii) > 0.45
        f(end+1) = "1ch";
    end

    if isfinite(ecgCorrScore(ii)) && ecgCorrScore(ii) > 0.35
        f(end+1) = "ECG";
    end

    if isfinite(eogCorrScore(ii)) && eogCorrScore(ii) > 0.35
        f(end+1) = "EOG";
    end

    if isfinite(artifactPenalty(ii)) && artifactPenalty(ii) > 0.45
        f(end+1) = "artifact";
    end

    if isempty(f)
        flags(ii) = "";
    else
        flags(ii) = strjoin(f, ',');
    end
end
end
function score = normalize_score_01(raw)

score = nan(size(raw));
valid = isfinite(raw);

if ~any(valid)
    return;
end

lo = prctile(raw(valid), 10);
hi = prctile(raw(valid), 90);

if hi <= lo || isnan(hi) || isnan(lo)
    score(valid) = 0.5;
else
    score(valid) = (raw(valid) - lo) ./ (hi - lo);
    score(valid) = max(0, min(1, score(valid)));
end
end
function idx = select_timecourse_channels(chanLabels, sensorType, layout, opts)

if nargin < 3
    layout = [];
end

if nargin < 4
    opts = struct();
end

ch = get_channel_groups(chanLabels);
sensorTypeNorm = lower(strrep(string(sensorType), '+', '_'));
sensorTypeNorm = strrep(sensorTypeNorm, '-', '_');
sensorTypeNorm = char(sensorTypeNorm);

idx = select_named_montage_channels(chanLabels, sensorType, opts);
if ~isempty(idx)
    idx = unique(idx(:), 'stable');
    return;
end

switch sensorTypeNorm

    case {'mag','magonly','mag_only','magnetometer','magnetometers'}
        idx = ch.magIdx;

    case {'grad','gradonly','grad_only','gradiometer','gradiometers'}
        idx = ch.gradIdx;

    case {'meg','allmeg','all_meg'}
        idx = ch.megIdx;

    case {'mag_ecg','magandecg'}
        idx = [ch.magIdx; ch.ecgIdx];

    case {'meg_ecg','megandecg'}
        idx = [ch.megIdx; ch.ecgIdx];

    case {'ecg'}
        idx = ch.ecgIdx;

    case {'eog'}
        idx = ch.eogIdx;

    case {'all'}
        idx = (1:numel(chanLabels))';

    case {'vertex','central','central_vertex','cz'}
        idx = select_named_montage_channels(chanLabels, 'vertex', opts);
        if isempty(idx)
            idx = select_layout_region_channels(chanLabels, layout, ch.magIdx, 'vertex');
        end

    case {'left_temporal','lefttemporal','lt','left_temp'}
        idx = select_named_montage_channels(chanLabels, 'left_temporal', opts);
        if isempty(idx)
            idx = select_layout_region_channels(chanLabels, layout, ch.magIdx, 'left_temporal');
        end

    case {'right_temporal','righttemporal','rt','right_temp'}
        idx = select_named_montage_channels(chanLabels, 'right_temporal', opts);
        if isempty(idx)
            idx = select_layout_region_channels(chanLabels, layout, ch.magIdx, 'right_temporal');
        end

    case {'frontal','front'}
        idx = select_named_montage_channels(chanLabels, 'frontal', opts);
        if isempty(idx)
            idx = select_layout_region_channels(chanLabels, layout, ch.magIdx, 'frontal');
        end

    case {'posterior','occipital','back'}
        idx = select_named_montage_channels(chanLabels, 'posterior', opts);
        if isempty(idx)
            idx = select_layout_region_channels(chanLabels, layout, ch.magIdx, 'posterior');
        end

    otherwise
        warning('Unknown montage/sensor type: %s. Using MAG.', sensorType);
        idx = ch.magIdx;
end

if isfield(opts, 'timeCourseAppendECGToMontages') && opts.timeCourseAppendECGToMontages
    isRegional = ismember(sensorTypeNorm, { ...
        'vertex','central','central_vertex','cz', ...
        'left_temporal','lefttemporal','lt','left_temp', ...
        'right_temporal','righttemporal','rt','right_temp', ...
        'frontal','front','posterior','occipital','back'});

    if isRegional
        idx = [idx(:); ch.ecgIdx(:)];
    end
end

idx = unique(idx(:), 'stable');
end

function idx = select_named_montage_channels(chanLabels, montageName, opts)

idx = [];

if ~isfield(opts, 'timeCourseMontageLabels')
    return;
end

montageField = matlab.lang.makeValidName(char(montageName));

if ~isfield(opts.timeCourseMontageLabels, montageField)
    return;
end

wanted = opts.timeCourseMontageLabels.(montageField);

if isempty(wanted)
    return;
end

wanted = upper(strtrim(string(wanted(:))));
available = upper(strtrim(string(chanLabels(:))));

[tf, loc] = ismember(wanted, available);
idx = loc(tf);
idx = idx(:);

if any(~tf)
    missing = wanted(~tf);
    fprintf('Montage %s: %d/%d requested sensors missing from loaded data.\n', ...
        montageField, numel(missing), numel(wanted));
end
end

function idx = select_layout_region_channels(chanLabels, layout, fallbackIdx, regionName)

idx = [];

if isempty(layout) || ~isstruct(layout) || ~isfield(layout, 'label') || ~isfield(layout, 'pos')
    idx = fallbackIdx;
    return;
end

layoutLabels = string(layout.label(:));
pos = layout.pos;

if isempty(layoutLabels) || isempty(pos) || size(pos,2) < 2
    idx = fallbackIdx;
    return;
end

[tf, loc] = ismember(layoutLabels, string(chanLabels(:)));

if ~any(tf)
    idx = fallbackIdx;
    return;
end

x = pos(:,1);
y = pos(:,2);

switch lower(regionName)

    case 'vertex'
        r = sqrt(x.^2 + y.^2);
        mask = r <= 0.48;

    case 'left_temporal'
        mask = x < -0.35 & abs(y) <= 0.65;

    case 'right_temporal'
        mask = x > 0.35 & abs(y) <= 0.65;

    case 'frontal'
        mask = y > 0.25;

    case 'posterior'
        mask = y < -0.25;

    otherwise
        mask = false(size(x));
end

idx = loc(tf & mask);
idx = idx(:);
idx = intersect(idx, fallbackIdx(:), 'stable');

if isempty(idx)
    warning('Montage %s selected no channels. Falling back to MAG.', regionName);
    idx = fallbackIdx;
end
end

function Xdisp = robust_display_scale(Xraw, scaleMode, pct, manualScale, ampMultiplier)

Xraw = single(Xraw);

if nargin < 2 || isempty(scaleMode)
    scaleMode = 'per_channel';
end

if nargin < 3 || isempty(pct)
    pct = 98;
end

if nargin < 4
    manualScale = [];
end

if nargin < 5 || isempty(ampMultiplier)
    ampMultiplier = 1.0;
end

X = Xraw;

% Remove median per channel for display
X = bsxfun(@minus, X, median(X, 2, 'omitnan'));

switch lower(scaleMode)

    case 'per_channel'

        scaleVal = prctile(abs(X), pct, 2);
        scaleVal(scaleVal == 0 | isnan(scaleVal)) = 1;
        Xdisp = bsxfun(@rdivide, X, scaleVal);

    case 'global'

        scaleVal = prctile(abs(X(:)), pct);
        if scaleVal == 0 || isnan(scaleVal)
            scaleVal = 1;
        end
        Xdisp = X ./ scaleVal;

    case 'manual'

        if isempty(manualScale) || manualScale == 0
            error('manualScale must be non-empty when scaleMode = manual.');
        end
        Xdisp = X ./ manualScale;

    otherwise

        warning('Unknown scaleMode=%s. Using per_channel.', scaleMode);
        scaleVal = prctile(abs(X), pct, 2);
        scaleVal(scaleVal == 0 | isnan(scaleVal)) = 1;
        Xdisp = bsxfun(@rdivide, X, scaleVal);
end

Xdisp = Xdisp .* ampMultiplier;
end

function eventTimeSec = get_current_event_time_sec(Tfull, iEvent, centerSampleLocal, FsReview)

% Prefer absolute event time from Step 6 when present. Fall back to loaded
% sample time so older MAT files still display sensibly.
eventTimeSec = NaN;

candidateNames = {'eventTimeSec', 'time_sec', 'timeSec', 'event_time_sec', ...
    'eventTimeLocalSec', 'modelCenterTimeSec'};

for ii = 1:numel(candidateNames)
    nm = candidateNames{ii};
    if ~ismember(nm, Tfull.Properties.VariableNames)
        continue;
    end

    val = Tfull.(nm)(iEvent,:);
    if iscell(val)
        if isempty(val{1})
            continue;
        end
        val = val{1};
    end

    if ischar(val)
        val = str2double(val);
    elseif isstring(val)
        val = str2double(char(val));
    elseif isnumeric(val) || islogical(val)
        if isempty(val)
            continue;
        end
        val = double(val(1));
    else
        continue;
    end

    if ~isempty(val) && isfinite(val)
        eventTimeSec = double(val);
        return;
    end
end

eventTimeSec = (double(centerSampleLocal) - 1) ./ FsReview;
end

function tSec = local_sample_to_event_time_sec(sampleLocal, Tfull, iEvent, referenceSampleLocal, FsReview)

refTimeSec = get_current_event_time_sec(Tfull, iEvent, referenceSampleLocal, FsReview);
if isempty(refTimeSec) || ~isfinite(refTimeSec)
    refTimeSec = (double(referenceSampleLocal) - 1) ./ FsReview;
end

tSec = refTimeSec + double(sampleLocal - referenceSampleLocal) ./ FsReview;
end

function [tPlot, eventPlotX, labelText] = make_display_time_axis(tRelative, eventTimeSec, opts)

modeText = 'MEG time';
if isfield(opts, 'timeAxisDisplayType') && ~isempty(opts.timeAxisDisplayType)
    modeText = char(string(opts.timeAxisDisplayType));
end

if strcmpi(modeText, 'Relative')
    tPlot = tRelative;
    eventPlotX = 0;
    labelText = 'Time around event (s)';
    return;
end

if isempty(eventTimeSec) || ~isfinite(eventTimeSec)
    eventTimeSec = 0;
end

tPlot = tRelative + eventTimeSec;
eventPlotX = eventTimeSec;
labelText = 'MNE browse time (s)';
end

function plot_selected_timecourses(ax, t, Xdisp, labels, iEvent, nEvents, probTxt, labelTxt, opts, notice)

axes(ax);
cla(ax);

nShow = size(Xdisp,1);
offset = opts.timeCourseOffset;

yBase = zeros(nShow,1);
isStim = review_stim_rows(labels);

hold on;

for kk = 1:nShow

    yBase(kk) = offset*(nShow-kk);
    y = Xdisp(kk,:) + yBase(kk);

    lab = upper(string(labels{kk}));

    if contains(lab, "ECG")
        plot(t, y, 'r', 'LineWidth', 1.0);
    elseif isStim(kk)
        stairs(t, y, 'Color', [0.29 0.39 0.55], 'LineWidth', 0.8);
    else
        plot(t, y, 'b', 'LineWidth', 0.6);
    end
end

if isfield(opts, 'currentListedEventPlotX') && ~isempty(opts.currentListedEventPlotX)
    markerX = opts.currentListedEventPlotX(:);
    for mm = 1:numel(markerX)
        xline(markerX(mm), opts.listedEventMarkerLineStyle, 'Color', opts.listedEventMarkerColor, 'LineWidth', opts.listedEventMarkerLineWidth);
    end
end

if isfield(opts, 'currentAutoSpikeEventPlotX') && ~isempty(opts.currentAutoSpikeEventPlotX)
    markerX = opts.currentAutoSpikeEventPlotX(:);
    for mm = 1:numel(markerX)
        xline(markerX(mm), opts.autoSpikeEventMarkerLineStyle, ...
            'Color', opts.autoSpikeEventMarkerColor, ...
            'LineWidth', opts.autoSpikeEventMarkerLineWidth);
    end
end

if ~isempty(iEvent)
    xEvent = 0;
    if isfield(opts, 'currentEventPlotX') && ~isempty(opts.currentEventPlotX)
        xEvent = opts.currentEventPlotX;
    end
    xline(xEvent, 'g', 'LineWidth', 1.5);
end

hold off;

if isfield(opts, 'currentTimeAxisLabel') && ~isempty(opts.currentTimeAxisLabel)
    xlabel(opts.currentTimeAxisLabel);
else
    xlabel('Time around event (s)');
end
ylabel(sprintf('%s channels', opts.timeCourseSensorType));

if isempty(iEvent)
    title('Recording inspection', 'Interpreter', 'none');
else
    title(sprintf('Event %d/%d%s | label=%s | %s', ...
        iEvent, nEvents, probTxt, labelTxt, opts.timeCourseSensorType), ...
        'Interpreter','none');
end

grid on;
axis tight;
missingRows = all(~isfinite(Xdisp), 2);
if any(missingRows)
    bounds = ylim(ax);
    margin = abs(offset) / 2;
    ylim(ax, [min(bounds(1), min(yBase)-margin), max(bounds(2), max(yBase)+margin)]);
    if numel(t) > 1, xlim(ax, t([1 end])); end
end
if ~isempty(notice)
    text(ax, 0.02, 0.98, notice, 'Units', 'normalized', 'VerticalAlignment', 'top', ...
        'BackgroundColor', 'w', 'Color', [0.32 0.19 0.06], 'FontSize', 8, 'Interpreter', 'none');
end



% Add y-axis sensor labels
if isfield(opts, 'timeCourseShowYLabels') && opts.timeCourseShowYLabels

    if ~isfield(opts, 'timeCourseYLabelEvery')
        opts.timeCourseYLabelEvery = 5;
    end

    if ~isfield(opts, 'timeCourseLabelFontSize')
        opts.timeCourseLabelFontSize = 6;
    end

    tickIdx = 1:opts.timeCourseYLabelEvery:nShow;

    % Always label ECG channels if present
    isEcg = contains(upper(string(labels)), "ECG");
    tickIdx = unique([tickIdx(:); find(isEcg(:))], 'stable');

    % MATLAB yticks must be increasing.
    tickVals = yBase(tickIdx);
    tickLabs = labels(tickIdx);

    [tickValsSorted, ordTick] = sort(tickVals, 'ascend');
    tickLabsSorted = tickLabs(ordTick);

    yticks(ax, tickValsSorted);
    yticklabels(ax, tickLabsSorted);

    set(ax, 'FontSize', opts.timeCourseLabelFontSize);
end
end

function idx = nearest_idx(t, val)

[~, idx] = min(abs(t - val));
end


function idx = select_sensor_map_channels(chanLabels, sensorType)

labels = upper(string(chanLabels));
isMEG = startsWith(labels, "MEG");

% Neuromag convention:
% MEGxxxx1 = magnetometer
% MEGxxxx2/3 = planar gradiometers
isMag  = isMEG & endsWith(labels, "1");
isGrad = isMEG & (endsWith(labels, "2") | endsWith(labels, "3"));

switch lower(sensorType)

    case {'mag','magnetometer','magnetometers'}
        idx = find(isMag);

    case {'grad','gradiometer','gradiometers'}
        idx = find(isGrad);

    case {'meg','allmeg','all_meg'}
        idx = find(isMEG);

    otherwise
        warning('Unknown sensorMapSensorType=%s. Using MAG.', sensorType);
        idx = find(isMag);
end

idx = idx(:);
end

function mode = normalize_event_timing_mode(value)
modeText = lower(strtrim(char(string(value))));
if contains(modeText, 'onset')
    mode = 'spike_onset';
elseif contains(modeText, 'gfp')
    mode = 'gfp_peak';
else
    mode = 'candidate';
end
end

function [iOnset, confidence, snrValue, method] = estimate_spike_onset_from_peak(XmegZ, iPeak, Fs, opts)
iOnset = NaN;
confidence = 0;
snrValue = NaN;
method = 'signed_topography_mad_no_onset';

if isempty(XmegZ) || ~isfinite(iPeak) || iPeak < 2 || iPeak > size(XmegZ,2) || ~isfinite(Fs) || Fs <= 0
    method = 'signed_topography_mad_invalid_input';
    return;
end

X = double(XmegZ);
topography = X(:, round(iPeak));
goodChannels = isfinite(topography);
if sum(goodChannels) < 4
    method = 'signed_topography_mad_too_few_channels';
    return;
end
X = X(goodChannels,:);
topography = topography(goodChannels);
X(~isfinite(X)) = 0;
denom = sum(topography.^2);
if ~isfinite(denom) || denom <= eps
    method = 'signed_topography_mad_zero_topography';
    return;
end

% Projection onto the GFP-peak topography preserves spike polarity while
% pooling information over the sensor array.
wave = (topography' * X) ./ denom;
nSmooth = max(1, round((double(opts.onsetSmoothMs) ./ 1000) .* Fs));
if mod(nSmooth,2) == 0
    nSmooth = nSmooth + 1;
end
if nSmooth > 1
    wave = movmean(wave, nSmooth, 2, 'Endpoints', 'shrink');
end

iPeak = round(iPeak);
baseLo = max(1, iPeak + round(double(opts.onsetBaselineSec(1)) .* Fs));
baseHi = min(numel(wave), iPeak + round(double(opts.onsetBaselineSec(2)) .* Fs));
searchLo = max(1, iPeak + round(double(opts.onsetSearchSec(1)) .* Fs));
searchHi = min(iPeak-1, iPeak + round(double(opts.onsetSearchSec(2)) .* Fs));
if baseHi <= baseLo || searchHi < searchLo
    method = 'signed_topography_mad_window_unavailable';
    return;
end

baseValues = wave(baseLo:baseHi);
baseValues = baseValues(isfinite(baseValues));
if numel(baseValues) < 5
    method = 'signed_topography_mad_baseline_unavailable';
    return;
end
baseCenter = median(baseValues);
baseSigma = 1.4826 .* median(abs(baseValues - baseCenter));
if ~isfinite(baseSigma) || baseSigma <= eps(max(1, abs(baseCenter)))
    baseSigma = std(baseValues);
end
if ~isfinite(baseSigma) || baseSigma <= eps
    method = 'signed_topography_mad_flat_baseline';
    return;
end

peakAmplitude = wave(iPeak) - baseCenter;
snrValue = peakAmplitude ./ baseSigma;
if ~isfinite(snrValue) || peakAmplitude <= 0 || snrValue < double(opts.onsetMinSnr)
    method = 'signed_topography_mad_low_snr';
    return;
end

threshold = baseCenter + max(double(opts.onsetThresholdMad) .* baseSigma, ...
    double(opts.onsetMinPeakFraction) .* peakAmplitude);
sustainThreshold = baseCenter + max(double(opts.onsetSustainMad) .* baseSigma, ...
    0.05 .* peakAmplitude);
nSustain = max(1, round((double(opts.onsetSustainMs) ./ 1000) .* Fs));

for kk = searchLo:searchHi
    sustainHi = kk + nSustain - 1;
    if sustainHi > iPeak
        break;
    end
    if wave(kk) >= threshold && all(wave(kk:sustainHi) >= sustainThreshold)
        iOnset = kk;
        break;
    end
end

if isfinite(iOnset)
    confidence = min(1, max(0, (snrValue - double(opts.onsetMinSnr)) ./ 7));
    method = 'signed_topography_mad';
end
end

function listedEveFile = export_listed_eve_file( ...
    Tlisted, eventSampleLocalListed, rawFile, FsReview, spikeCode, noSpikeCode, listedCode, outMat, listLabel)
[outDir, outBase, ~] = fileparts(outMat);
if nargin < 9 || isempty(listLabel)
    listLabel = 'listed';
end
listLabel = regexprep(char(listLabel), '[^A-Za-z0-9_-]', '_');
if isempty(listLabel)
    listLabel = 'listed';
end
listedEveFile = fullfile(outDir, sprintf('%s_listed_%s_n%d.eve', outBase, listLabel, height(Tlisted)));
hdr = ft_read_header(rawFile);
if isfield(hdr, 'orig') && isfield(hdr.orig, 'sfreq')
    fs_hdr = hdr.orig.sfreq;
else
    fs_hdr = hdr.Fs;
end
try
    first_samp = double(hdr.orig.raw.first_samp);
catch
    first_samp = 0;
end
fid = fopen(listedEveFile, 'w');
assert(fid > 0, 'Cannot open listed EVE file: %s', listedEveFile);
cleanupObj = onCleanup(@() fclose(fid));
% Header/seed line for mbrowse compatibility
fprintf(fid, '%d\t%f\t%d\t%d\t%s\n', ...
    first_samp, first_samp/fs_hdr, 0, 0, 'listed');
nListed = height(Tlisted);
nSpike = 0;
nNoSpike = 0;
nUnreviewed = 0;
for ii = 1:nListed
    code = listedCode;
    if ismember('reviewLabel', Tlisted.Properties.VariableNames)
        lab = Tlisted.reviewLabel(ii);
        if ~isnan(lab) && lab == 1
            code = spikeCode;
            nSpike = nSpike + 1;
        elseif ~isnan(lab) && lab == 0
            code = noSpikeCode;
            nNoSpike = nNoSpike + 1;
        else
            nUnreviewed = nUnreviewed + 1;
        end
    else
        nUnreviewed = nUnreviewed + 1;
    end
    if ii <= numel(eventSampleLocalListed) && isfinite(eventSampleLocalListed(ii))
        [samp, ~, tsec] = local_sample_to_eve_clock(eventSampleLocalListed(ii), FsReview, fs_hdr, first_samp);
    elseif ismember('eventTimeSec', Tlisted.Properties.VariableNames)
        [samp, tsec] = display_time_to_eve_clock(double(Tlisted.eventTimeSec(ii)), fs_hdr, first_samp);
    elseif ismember('time_sec', Tlisted.Properties.VariableNames)
        [samp, tsec] = display_time_to_eve_clock(double(Tlisted.time_sec(ii)), fs_hdr, first_samp);
    elseif ismember('eventSample', Tlisted.Properties.VariableNames)
        [samp, tsec] = display_time_to_eve_clock(double(round(Tlisted.eventSample(ii))) ./ fs_hdr, fs_hdr, first_samp);
    elseif ismember('sample', Tlisted.Properties.VariableNames)
        [samp, tsec] = display_time_to_eve_clock(double(round(Tlisted.sample(ii))) ./ fs_hdr, fs_hdr, first_samp);
    else
        [samp, tsec] = display_time_to_eve_clock(first_samp ./ fs_hdr, fs_hdr, first_samp);
    end
    fprintf(fid, '%d\t%f\t%d\t%d\n', round(samp), tsec, 0, code);
end
fprintf('Listed EVE contents: listed=%d, reviewed spike=%d, reviewed no-spike=%d, unreviewed/listed-code=%d\n', ...
    nListed, nSpike, nNoSpike, nUnreviewed);
end
function [samp, tRel, tsec] = local_sample_to_eve_clock(sampleLocal, FsReview, fs_hdr, first_samp)
sampleLocal = double(sampleLocal);
tRel = (sampleLocal - 1) ./ double(FsReview);
tRel(~isfinite(tRel)) = NaN;
samp = floor(tRel .* double(fs_hdr)) + double(first_samp);
tsec = tRel + double(first_samp) ./ double(fs_hdr);
end
function [samp, tsec] = display_time_to_eve_clock(displayTimeSec, fs_hdr, first_samp)
displayTimeSec = double(displayTimeSec);
tRel = displayTimeSec - double(first_samp) ./ double(fs_hdr);
tRel(~isfinite(tRel)) = NaN;
samp = floor(tRel .* double(fs_hdr)) + double(first_samp);
tsec = displayTimeSec;
end
function reviewedEveFile = export_reviewed_eve_file( ...
    Treviewed, eventSampleLocal, rawFile, FsReview, spikeCode, noSpikeCode, outMat)
[outDir, outBase, ~] = fileparts(outMat);
reviewedEveFile = fullfile(outDir, [outBase '_reviewed_1111_2222.eve']);
hdr = ft_read_header(rawFile);
if isfield(hdr, 'orig') && isfield(hdr.orig, 'sfreq')
    fs_hdr = hdr.orig.sfreq;
else
    fs_hdr = hdr.Fs;
end
try
    first_samp = double(hdr.orig.raw.first_samp);
catch
    first_samp = 0;
end
fid = fopen(reviewedEveFile, 'w');
assert(fid > 0, 'Cannot open reviewed EVE file: %s', reviewedEveFile);
% Header/seed line for mbrowse compatibility
fprintf(fid, '%d\t%f\t%d\t%d\t%s\n', ...
    first_samp, first_samp/fs_hdr, 0, 0, 'reviewed');
nSpike = 0;
nNoSpike = 0;
for ii = 1:height(Treviewed)
    lab = Treviewed.reviewLabel(ii);
    % Skip unsure/unreviewed rows
    if isnan(lab)
        continue;
    end
    if lab == 1
        code = spikeCode;
        nSpike = nSpike + 1;
    elseif lab == 0
        code = noSpikeCode;
        nNoSpike = nNoSpike + 1;
    else
        continue;
    end
    % Encode the target event using the same offset convention as mc_spike_detect.
    if ii <= numel(eventSampleLocal) && isfinite(eventSampleLocal(ii))
        [samp, ~, tsec] = local_sample_to_eve_clock(eventSampleLocal(ii), FsReview, fs_hdr, first_samp);
    elseif ismember('eventTimeSec', Treviewed.Properties.VariableNames)
        [samp, tsec] = display_time_to_eve_clock(double(Treviewed.eventTimeSec(ii)), fs_hdr, first_samp);
    elseif ismember('eventSample', Treviewed.Properties.VariableNames)
        [samp, tsec] = display_time_to_eve_clock(double(round(Treviewed.eventSample(ii))) ./ fs_hdr, fs_hdr, first_samp);
    else
        [samp, tsec] = display_time_to_eve_clock(first_samp ./ fs_hdr, fs_hdr, first_samp);
    end
    fprintf(fid, '%d\t%f\t%d\t%d\n', ...
        round(samp), tsec, 0, code);
end
fclose(fid);
fprintf('Reviewed EVE contents: spike=%d, no-spike=%d\n', nSpike, nNoSpike);
end
function [outlierScore, isOutlier] = compute_auto_spike_outlier_score(T, pseudoLabel)

N = height(T);
outlierScore = zeros(N,1);
isOutlier = false(N,1);

if N == 0
    return;
end

isAutoSpike = strcmpi(cellstr(string(pseudoLabel)), 'auto-spike');
if sum(isAutoSpike) < 3
    return;
end

lowBad = {'probSpike', 'spikeScore', 'sharpnessScore', 'fieldFocalityScore', 'spikeWaveCorr'};
highBad = {'artifactScore', 'artifactPenalty', 'ecgCorrScore', 'eogCorrScore', 'sharpnessWidthMs'};

for mm = 1:numel(lowBad)
    nm = lowBad{mm};
    if ~ismember(nm, T.Properties.VariableNames)
        continue;
    end
    x = double(T.(nm));
    vals = x(isAutoSpike & isfinite(x));
    if numel(vals) < 3
        continue;
    end
    q10 = prctile(vals, 10);
    outlierScore = outlierScore + double(isAutoSpike & isfinite(x) & x < q10);
end

for mm = 1:numel(highBad)
    nm = highBad{mm};
    if ~ismember(nm, T.Properties.VariableNames)
        continue;
    end
    x = double(T.(nm));
    vals = x(isAutoSpike & isfinite(x));
    if numel(vals) < 3
        continue;
    end
    q90 = prctile(vals, 90);
    outlierScore = outlierScore + double(isAutoSpike & isfinite(x) & x > q90);
end

if ismember('spikeWaveCorr', T.Properties.VariableNames)
    x = double(T.spikeWaveCorr);
    outlierScore = outlierScore + double(isAutoSpike & isfinite(x) & x < 0.45);
end
if ismember('artifactScore', T.Properties.VariableNames)
    x = double(T.artifactScore);
    outlierScore = outlierScore + double(isAutoSpike & isfinite(x) & x > 0.35);
end
if ismember('sharpnessWidthMs', T.Properties.VariableNames)
    x = double(T.sharpnessWidthMs);
    outlierScore = outlierScore + double(isAutoSpike & isfinite(x) & x > 80);
end

isOutlier = isAutoSpike & outlierScore >= 2;
end

function s = format_nav_number(x, nDigits)

if nargin < 2 || isempty(nDigits)
    nDigits = 2;
end

if isempty(x) || ~isfinite(x)
    s = '';
    return;
end

fmt = ['% .' num2str(nDigits) 'f'];
fmt = strrep(fmt, ' ', '');
s = sprintf(fmt, x);

% Keep the table compact: 0.8900 -> 0.89, 1.00 -> 1.
if nDigits > 0
    while ~isempty(s) && s(end) == '0'
        s(end) = [];
    end
    if ~isempty(s) && s(end) == '.'
        s(end) = [];
    end
end
end

function [rBest, lagMs, chBest, wBest] = score_spike_wave_template(Xi, t, spikeTemplate, tTemplate)

peakWin = [-0.04 0.04];
maxLagSec = 0.020;

rBest = nan;
lagMs = nan;
chBest = nan;
wBest = nan(size(tTemplate));

if isempty(Xi) || isempty(t)
    return;
end

peakIdx = find(t >= peakWin(1) & t <= peakWin(2));
if isempty(peakIdx)
    return;
end

% GFP finds approximate event peak
gfp = sqrt(mean(Xi.^2, 1));
[~, kRel] = max(gfp(peakIdx));
kPeak = peakIdx(kRel);

% Top signed channel at peak
[~, chBest] = max(abs(Xi(:, kPeak)));

% Candidate waveform resampled onto template time axis
w = interp1(t, Xi(chBest,:), tTemplate, 'linear', nan);

% Flip polarity so peak near 0 is positive
[~, zeroRel] = min(abs(tTemplate));
if ~isnan(w(zeroRel)) && w(zeroRel) < 0
    w = -w;
end

% Normalize
good = isfinite(w);
if nnz(good) < 5
    return;
end

scale = max(abs(w(good)));
if scale <= 0
    return;
end
w = w ./ scale;

tmpl = spikeTemplate(:)';
tmplGood = isfinite(tmpl);

dt = median(diff(tTemplate));
maxLagSamp = round(maxLagSec / dt);

for lag = -maxLagSamp:maxLagSamp
    ws = shift_with_nan(w, lag);

    ok = isfinite(ws) & tmplGood;
    if nnz(ok) < 5
        continue;
    end

    r = corr(ws(ok)', tmpl(ok)');

    if isnan(r)
        continue;
    end

    if isnan(rBest) || r > rBest
        rBest = r;
        lagMs = lag * dt * 1000;
        wBest = ws;
    end
end
end

function y = shift_with_nan(x, shift)
y = nan(size(x));

if shift == 0
    y = x;
elseif shift > 0
    y((1+shift):end) = x(1:(end-shift));
else
    shift = abs(shift);
    y(1:(end-shift)) = x((1+shift):end);
end
end
function templateFile = resolve_spike_template_file(templateFile)
if nargin < 1 || isempty(templateFile)
    templateFile = '';
end

candidates = {};
if ~isempty(templateFile)
    templateFile = char(templateFile);
    candidates{end+1} = templateFile;
    [~, templateName, templateExt] = fileparts(templateFile);
else
    templateName = 'Step10_spike_wave_template_reviewed';
    templateExt = '.mat';
end
if isempty(templateExt), templateExt = '.mat'; end

try
    if isdeployed
        candidates{end+1} = fullfile(ctfroot, [templateName templateExt]);
        candidates{end+1} = fullfile(ctfroot, 'model', [templateName templateExt]);
        candidates{end+1} = fullfile(ctfroot, 'Step10_spike_wave_template_reviewed.mat');
        candidates{end+1} = fullfile(ctfroot, 'model', 'Step10_spike_wave_template_reviewed.mat');
    end
catch
end

seen = {};
for ii = 1:numel(candidates)
    p = char(candidates{ii});
    if isempty(p) || any(strcmp(seen, p))
        continue;
    end
    seen{end+1} = p; %#ok<AGROW>
    if exist(p, 'file') == 2
        templateFile = p;
        return;
    end
end
end

function ftRoot = resolve_fieldtrip_root(opts)
candidates = {};

if isfield(opts, 'ftRoot') && ~isempty(opts.ftRoot)
    candidates{end+1} = char(opts.ftRoot);
end

if ~isdeployed
    fieldtripDefaults = which('ft_defaults');
    if ~isempty(fieldtripDefaults)
        candidates{end+1} = fileparts(fieldtripDefaults);
    end
end

candidates = [candidates, { ...
    '/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022', ...
    '/MEG_data/MEG_Tools/fieldtrip_2022', ...
    '/MEG_data/MEG_Tools/fieldtrip', ...
    '/data/MEG/meg_tools/fieldtrip/fieldtrip_2022'}];

try
    if isdeployed
        candidates = [candidates, { ...
            fullfile(ctfroot, 'fieldtrip_compile'), ...
            fullfile(ctfroot, 'fieldtrip'), ...
            fullfile(ctfroot, 'fieldtrip_2022')}];
    end
catch
end

seen = {};
for ii = 1:numel(candidates)
    p = char(candidates{ii});
    if isempty(p)
        continue;
    end
    if any(strcmp(seen, p))
        continue;
    end
    seen{end+1} = p; %#ok<AGROW>
    if exist(p, 'dir') && exist(fullfile(p, 'ft_defaults.m'), 'file')
        ftRoot = p;
        return;
    end
end

error('FieldTrip folder not found. Tried: %s', strjoin(seen, ' | '));
end

function tf = has_cached_review_support_scores(Tfull)
required = {'spikeScore','artifactScore','reviewAidScore','spatialClusterScore', ...
    'sharpnessScore','regionalityScore','fieldFocalityScore','classicTransientScore', ...
    'transientStrengthScore','pseudoLabel','reviewFlags'};
tf = istable(Tfull) && all(ismember(required, Tfull.Properties.VariableNames));
end

function report_review_startup_progress(opts, fraction, messageText)
if ~isstruct(opts) || ~isfield(opts, 'progressCallback') || ...
        ~isa(opts.progressCallback, 'function_handle')
    return;
end
fraction = max(0, min(1, double(fraction)));
try
    opts.progressCallback(fraction, messageText);
    drawnow limitrate;
catch
    % Progress reporting must never prevent the reviewer from opening.
end
end
