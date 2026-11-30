function Step7a32_Interactive_Review_Completed_Model_Events(filePattern, step6OutDir)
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

clc;

%% ======================== USER SETTINGS =================================

opts.ftRoot  = '/data/MEG/meg_tools/fieldtrip/fieldtrip_2022';
opts.mneRoot = '/MEG_data/MEG_Tools/mne';

% % Folder containing Step 6 completed full MAT files
% opts.step6OutDir = '/home/vyoussofzadeh/github/MCW-MEGlab/MCW-MEGlab/Projects/Deeplearning_spike/Data/model_outputs_gt75_bp5_50_m250_p500';
% % Pattern from Step 6 batch output
% opts.filePattern = '*_model_candidates_gt75_refined_full.mat';

opts.step6OutDir = step6OutDir; %'/data/MEG/Research/SpikeDetection/DL_modeloutput';
opts.filePattern = filePattern;% 'baer_jessica_Run02_spont_eyesclosed_raw_t_sss_ecgClean_raw_DS_model_candidates_gt70_refined_full.mat';

% opts.navigatorTableFontSize = 5;   % try 6 if still too large

% Review window around each event
opts.reviewWinSec = [-0.750 0.750];

% Local peak search window shown in display
opts.peakSearchSec = [-0.150 0.150];

% Overlay currently listed/table-filtered candidates on the time-course panel
opts.showListedEventMarkers = true;
opts.listedEventMarkerColor = [0.95 0.20 0.00];
opts.listedEventMarkerLineStyle = '--';
opts.listedEventMarkerLineWidth = 2.0;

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

% Split the plots and candidate table into two figures so the table can show
% all score columns without squeezing the review traces.
opts.useSeparateNavigatorFigure = true;

opts.mainFigPosition    = [0.03 0.10 0.64 0.80];
opts.navigatorFigPosition = [0.68 0.10 0.30 0.80];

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
opts.separateProbPanelPos      = [0.00 0.00 0.001 0.001];
opts.separateNavigatorPanelPos = [0.00 0.00 1.00 1.00];
opts.separateNavigatorTablePosition = [0.02 0.15 0.96 0.74];

% Axes inside left plot panel only
opts.axTimePos = [0.08 0.08 0.48 0.86];
opts.axGfpPos  = [0.62 0.73 0.34 0.15];
opts.axMapPos  = [0.56 0.05 0.41 0.60];

% Candidate table fills right panel
opts.navigatorTablePosition = [0.02 0.15 0.96 0.77];
opts.navigatorTableFontSize = 9;
opts.navigatorColumnWidth = {38, 62, 62, 62, 52, 48, 48, 78, 64, 42, 48, 48, 48, 50, 58, 92, 78, 80, 78};
opts.navigatorDecimalDigits = 2;
opts.navigatorAutoFbFilterOptions = {'All', 'auto-spike', 'auto-spike outliers', 'review', 'hard-FP', 'auto-no-spike', 'human-spike', 'human-no-spike'};
opts.navigatorAutoFbFilter = 'All';
opts.navigatorHelpPosition = [0.02 0.01 0.96 0.12];
opts.navigatorHelpFontSize = 8;
opts.navigatorHelpText = { ...
    'Idx=event # | Time=active/export time, corrected when Snap GFP is on | ModelT=original model/event time | GfpTime=local GFP peak time | SnapMs=GFP-model offset'; ...
    'Prob=model p | Tpl=template corr | Topo=topomap cluster | Foc=focality | Out=auto-spike outlier | Krt=kurtosis | Aid=review aid | AutoFB/Review=labels'};

% Plot x-axis can show either the real MEG recording time or the centered
% event window. Calculations still use the centered event window internally.
opts.timeAxisDisplayOptions = {'MEG time', 'Relative'};
opts.timeAxisDisplayType = 'MEG time';
opts.snapToGfpPeakDefault = false;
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

% Load ECG along with MEG for visual inspection
opts.reviewLoadChannels = 'all';

% Main left time-course panel / montage.
% Press v in the GUI to cycle forward, Shift+V to cycle backward.
% The dropdown is populated from the full MCW/Neuromag montage list below.
opts.timeCourseSensorType = 'MAGONLY-EEG';
opts.timeCourseMontages = { ...
    'MAGONLY-EEG', ...
    'MAGONLY', ...
    'Bipolar-NegativeUp', ...
    'EEGMCW montage NegativeUp', ...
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
    'MEG2531', 'MEG2541', 'MEG2611', 'MEG2621', 'MEG2631', 'MEG2641', 'Fp1-F7', 'F7-T7', ...
    'T7-P7', 'P7-O1', 'Fp1-F3', 'F3-C3', 'C3-P3', 'P3-O1', 'Fz-Cz', 'Cz-Pz', ...
    'Fp2-F8', 'F8-T8', 'T8-P8', 'P8-O2', 'Fp2-F4', 'F4-C4', 'C4-P4', 'P4-O2', ...
    'ECG064'; ...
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
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('Bipolar-NegativeUp')) = { ...
    'Fp1-F7', 'F7-T7', 'T7-P7', 'P7-O1', 'Fp1-F3', 'F3-C3', 'C3-P3', 'P3-O1', ...
    'Fz-Cz', 'Cz-Pz', 'Fp2-F8', 'F8-T8', 'T8-P8', 'P8-O2', 'Fp2-F4', 'F4-C4', ...
    'C4-P4', 'P4-O2', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('EEGMCW montage NegativeUp')) = { ...
    'F7', 'T7', 'P7', 'O1', 'FP1', 'F3', 'C3', 'P3', ...
    'Fz', 'Cz', 'Pz', 'F8', 'T8', 'P8', 'O2', 'Fp2', ...
    'F4', 'C4', 'P4', 'ECG064'; ...
    };
opts.timeCourseMontageLabels.(matlab.lang.makeValidName('Transverse_NegativeUp')) = { ...
    'Fp1-Fp2', 'F7-F3', 'F3-FZ', 'FZ-F4', 'F4-F8', 'T9-T7', 'T7-C3', 'C3-Cz', ...
    'Cz-C4', 'C4-T8', 'T8-T10', 'P7-P3', 'P3-Pz', 'Pz-P4', 'P4-P8', 'O1-O2', ...
    'ECG064', 'STI 014', 'STI101', 'STI102'; ...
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

%% ======================== INITIALIZE ====================================

if exist(opts.ftRoot, 'dir')
    addpath(opts.ftRoot);
    ft_defaults;
else
    error('FieldTrip folder not found: %s', opts.ftRoot);
end

if exist(opts.mneRoot, 'dir')
    addpath(genpath(opts.mneRoot));
end

rehash toolboxcache;

%% ---- Load reviewed spike waveform template -----------------------------

opts.spikeTemplate = [];
opts.tSpikeTemplate = [];

if isfield(opts, 'useSpikeWaveTemplate') && opts.useSpikeWaveTemplate && ...
        isfield(opts, 'spikeTemplateFile') && exist(opts.spikeTemplateFile, 'file') == 2
    TT = load(opts.spikeTemplateFile, 'spikeWaveTemplate', 'tTemplate');
    opts.spikeTemplate = TT.spikeWaveTemplate;
    opts.tSpikeTemplate = TT.tTemplate;
    fprintf('Loaded spike waveform template:\n%s\n', opts.spikeTemplateFile);
elseif isfield(opts, 'useSpikeWaveTemplate') && opts.useSpikeWaveTemplate
    warning('Spike waveform template not found. Template scoring skipped: %s', opts.spikeTemplateFile);
end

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

for ff = sel(:)'

    fprintf('\n============================================================\n');
    fprintf('Reviewing file %d/%d:\n%s\n', ff, numel(step6Files), step6Files{ff});
    fprintf('============================================================\n');

    review_one_step6_file(step6Files{ff}, opts);
end

fprintf('\nAll selected files reviewed/saved.\n');

end

%% ========================================================================
% Main review function
% ========================================================================

function review_one_step6_file(step6MatFile, opts)

[step6Dir, step6Base, ~] = fileparts(step6MatFile);

outMat  = fullfile(step6Dir, [step6Base '_interactive_reviewed.mat']);
outCsv  = fullfile(step6Dir, [step6Base '_interactive_reviewed.csv']);
outXlsx = fullfile(step6Dir, [step6Base '_interactive_reviewed.xlsx']);

%% ---- Load Step 6 output ----

S = load(step6MatFile);

if ~isfield(S, 'Tfull')
    error('Step 6 MAT file does not contain Tfull: %s', step6MatFile);
end

if ~isfield(S, 'opts')
    error('Step 6 MAT file does not contain opts: %s', step6MatFile);
end

Tfull = S.Tfull;
opts6 = S.opts;

if height(Tfull) == 0
    warning('No events in Tfull: %s', step6MatFile);
    return;
end

if isfield(S, 'Tfull') && height(S.Tfull) > 0
    rawFile = S.Tfull.rawFile{1};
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

[dataMat, chanLabels, Fs] = load_meg_for_review(rawFile, opts, opts6);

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

% Use model Fs if available
if isfield(S, 'FsModel')
    FsReview = S.FsModel;
else
    FsReview = Fs;
end

if abs(Fs - FsReview) > 1e-6
    warning('Loaded Fs %.3f differs from Step 6 FsModel %.3f. Using loaded Fs.', Fs, FsReview);
    FsReview = Fs;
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

eventSampleLocal = get_candidate_local_samples(Tfull, FsReview, fs_hdr, first_samp);

valid = eventSampleLocal > 1 & eventSampleLocal < size(dataMat,2);
if any(~valid)
    fprintf('Dropping %d events outside recording boundaries.\n', sum(~valid));
    Tfull = Tfull(valid,:);
    eventSampleLocal = eventSampleLocal(valid);
end

if isempty(eventSampleLocal)
    warning('No valid events to review after boundary check.');
    return;
end

% GFP snap metadata is filled lazily as events are displayed.
eventSampleLocalGfpPeak = eventSampleLocal;
if ~ismember('gfpPeakSampleLocal', Tfull.Properties.VariableNames)
    Tfull.gfpPeakSampleLocal = nan(height(Tfull),1);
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

%% ---- Prepare sensor layout ----

dataLite = [];
dataLite.label = chanLabels(megModelIdx);
dataLite.fsample = FsReview;
dataLite.trial = {dataMat(megModelIdx,1:min(size(dataMat,2), round(FsReview)))};
dataLite.time = {(0:size(dataLite.trial{1},2)-1)/FsReview};

layout = get_sensor_layout(dataLite, chanLabels(megModelIdx), opts);

if ~isfield(opts, 'computeReviewSupportScores') || opts.computeReviewSupportScores
    Tfull = add_review_support_scores( ...
        Tfull, eventSampleLocal, dataMat, chanLabels, FsReview, ...
        megModelIdx, layout, mu, sig, opts, opts.spikeTemplate, opts.tSpikeTemplate);
end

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

if ~isfield(opts, 'timeCourseMontages') || isempty(opts.timeCourseMontages)
    opts.timeCourseMontages = {opts.timeCourseSensorType};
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
state.snapToGfpPeak = logical(opts.snapToGfpPeakDefault);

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

%% ---- Create interactive figure ----
% %% ---- Create single-window GUI ------------------------------------------

fig = figure('Name', sprintf('Spike feedback review: %s', step6Base), ...
    'Color','w', ...
    'Units','normalized', ...
    'Position', opts.mainFigPosition, ...
    'WindowKeyPressFcn',@onKey, ...
    'CloseRequestFcn',@(src,event)saveAndQuit());

navFig = [];

if isfield(opts, 'useSeparateNavigatorFigure') && opts.useSeparateNavigatorFigure

    navFig = figure('Name', sprintf('Candidate navigator: %s', step6Base), ...
        'Color','w', ...
        'Units','normalized', ...
        'Position', opts.navigatorFigPosition, ...
        'WindowKeyPressFcn',@onKey, ...
        'CloseRequestFcn',@(src,event)saveAndQuit());

    controlPanel = uipanel('Parent', fig, ...
        'Units','normalized', ...
        'Position', opts.controlPanelPos, ...
        'BackgroundColor',[0.94 0.94 0.94], ...
        'BorderType','etchedin');

    probPanel = uipanel('Parent', fig, ...
        'Units','normalized', ...
        'Position', opts.separateProbPanelPos, ...
        'BackgroundColor','w', ...
        'BorderType','etchedin');

    plotPanel = uipanel('Parent', fig, ...
        'Units','normalized', ...
        'Position', opts.separatePlotPanelPos, ...
        'BackgroundColor','w', ...
        'BorderType','none');

    navigatorPanel = uipanel('Parent', navFig, ...
        'Units','normalized', ...
        'Position', opts.separateNavigatorPanelPos, ...
        'Title','Candidate navigator', ...
        'FontWeight','bold', ...
        'BackgroundColor','w');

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
        'Title','Candidate navigator', ...
        'FontWeight','bold', ...
        'BackgroundColor','w');
end

% Full-width probability strip
axProb = axes('Parent', probPanel, ...
    'Units','normalized', ...
    'Position', [0.035 0.14 0.94 0.78]);

% Axes inside plot panel
axTime = axes('Parent', plotPanel, ...
    'Units','normalized', ...
    'Position', opts.axTimePos);

axGfp = axes('Parent', plotPanel, ...
    'Units','normalized', ...
    'Position', opts.axGfpPos);

axMap = axes('Parent', plotPanel, ...
    'Units','normalized', ...
    'Position', opts.axMapPos);

navTable = [];
autoFbDropdown = [];
montageDropdown = [];
gfpDropdown = [];
mapDropdown = [];
mapWinStartEdit = [];
mapWinEndEdit = [];
timeAxisDropdown = [];
snapGfpCheckbox = [];
winStartEdit = [];
winEndEdit = [];
ampScaleEdit = [];
traceGapEdit = [];
probFig = [];
probFigAx = [];
listedMarkersCheckbox = [];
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

figure(fig);
drawnow;
plotCurrent();
drawnow;

uiwait(fig);

%% ===================== Nested callbacks ==============================

    function add_buttons()

        delete(findall(controlPanel, 'Type', 'uicontrol'));

        bg = [0.94 0.94 0.94];
        labelColor = [0.18 0.18 0.18];

        % ---------------- Row 1: review actions ----------------
        y1 = 0.68;
        h1 = 0.22;

        uicontrol('Parent',controlPanel,'Style','text','String','Review', ...
            'Units','normalized','Position',[0.005 y1 0.055 h1], ...
            'BackgroundColor',bg,'ForegroundColor',labelColor, ...
            'FontWeight','bold','HorizontalAlignment','left');

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Spike (1)', ...
            'Units','normalized','Position',[0.065 y1 0.070 h1], ...
            'Callback',@(src,event)setLabelAndNext(1));

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','No spike (0)', ...
            'Units','normalized','Position',[0.140 y1 0.085 h1], ...
            'Callback',@(src,event)setLabelAndNext(0));

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Unsure (u)', ...
            'Units','normalized','Position',[0.230 y1 0.075 h1], ...
            'Callback',@(src,event)setLabelAndNext(NaN));

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Save (s)', ...
            'Units','normalized','Position',[0.350 y1 0.065 h1], ...
            'Callback',@(src,event)saveReview());

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Save + Quit (q)', ...
            'Units','normalized','Position',[0.420 y1 0.105 h1], ...
            'Callback',@(src,event)saveAndQuit());

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','mbrowse (m)', ...
            'Units','normalized','Position',[0.535 y1 0.090 h1], ...
            'Callback',@(src,event)openMbrowse());

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Quit no save (Q)', ...
            'Units','normalized','Position',[0.880 y1 0.110 h1], ...
            'Callback',@(src,event)quitWithoutSaving());

        % ---------------- Row 2: navigation ----------------
        y2 = 0.38;
        h2 = 0.20;

        uicontrol('Parent',controlPanel,'Style','text','String','Navigate', ...
            'Units','normalized','Position',[0.005 y2 0.060 h2], ...
            'BackgroundColor',bg,'ForegroundColor',labelColor, ...
            'FontWeight','bold','HorizontalAlignment','left');

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Back (b)', ...
            'Units','normalized','Position',[0.070 y2 0.060 h2], ...
            'Callback',@(src,event)goBack());

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Next (n)', ...
            'Units','normalized','Position',[0.135 y2 0.060 h2], ...
            'Callback',@(src,event)goNext());

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Next unrev (x)', ...
            'Units','normalized','Position',[0.200 y2 0.090 h2], ...
            'Callback',@(src,event)jumpToNextUnreviewed());

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Jump # (j)', ...
            'Units','normalized','Position',[0.295 y2 0.075 h2], ...
            'Callback',@(src,event)jumpToEventNumber());

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Prev spike (z)', ...
            'Units','normalized','Position',[0.375 y2 0.085 h2], ...
            'Callback',@(src,event)jumpToReviewedLabel(1, -1));

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Next spike (c)', ...
            'Units','normalized','Position',[0.465 y2 0.085 h2], ...
            'Callback',@(src,event)jumpToReviewedLabel(1, +1));

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Prev no (a)', ...
            'Units','normalized','Position',[0.555 y2 0.075 h2], ...
            'Callback',@(src,event)jumpToReviewedLabel(0, -1));

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Next no (d)', ...
            'Units','normalized','Position',[0.635 y2 0.075 h2], ...
            'Callback',@(src,event)jumpToReviewedLabel(0, +1));

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','High p unrev (h)', ...
            'Units','normalized','Position',[0.720 y2 0.110 h2], ...
            'Callback',@(src,event)jumpToHighestProbUnreviewed());

        % ---------------- Row 3: display controls ----------------
        y3a = 0.17;
        y3b = 0.02;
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

        snapGfpCheckbox = uicontrol('Parent',controlPanel,'Style','checkbox','String','Snap GFP', ...
            'Units','normalized','Position',[0.700 y3a 0.085 h3], ...
            'Value', double(state.snapToGfpPeak), ...
            'BackgroundColor',bg, ...
            'Callback',@onSnapGfpCheckbox);

        uicontrol('Parent',controlPanel,'Style','pushbutton','String','Prob plot', ...
            'Units','normalized','Position',[0.795 y3a 0.075 h3], ...
            'Callback',@(src,event)openProbabilityPlot());

        uicontrol('Parent',controlPanel,'Style','text','String','Trace Win', ...
            'Units','normalized','Position',[0.070 y3b 0.060 h3], ...
            'BackgroundColor',bg,'HorizontalAlignment','right');

        winStartEdit = uicontrol('Parent',controlPanel,'Style','edit', ...
            'String', sprintf('%.2f', opts.reviewWinSec(1)), ...
            'Units','normalized','Position',[0.135 y3b 0.045 h3], ...
            'BackgroundColor','w', ...
            'Callback',@onReviewWindowEdit);

        winEndEdit = uicontrol('Parent',controlPanel,'Style','edit', ...
            'String', sprintf('%.2f', opts.reviewWinSec(2)), ...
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
    end

    function plotCurrent()

        try

            if state.i < 1
                state.i = 1;
            end

            if state.i > height(Tfull)
                state.i = height(Tfull);
            end

            c = eventSampleLocal(state.i);

            nPre  = round(abs(opts.reviewWinSec(1)) * FsReview);
            nPost = round(abs(opts.reviewWinSec(2)) * FsReview);

            idx = (c-nPre):(c+nPost);

            if min(idx) < 1 || max(idx) > size(dataMat,2)
                warning('Candidate window outside range.');
                return;
            end

            t = ((idx(:) - c) ./ FsReview)';
            eventTimeSec = get_current_event_time_sec(Tfull, state.i, c, FsReview);
            [tPlot, eventPlotX, timeAxisLabel] = make_display_time_axis(t, eventTimeSec, opts);
            opts.currentEventPlotX = eventPlotX;
            opts.currentTimeAxisRange = [min(tPlot) max(tPlot)];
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

            XmegRaw = single(dataMat(megModelIdxLocal, idx));  % MEG only, Cmeg x T

            % Normalize MEG channels using model mu/sig if dimensions match
            if numel(mu) == size(XmegRaw,1)
                XmegZ = bsxfun(@rdivide, bsxfun(@minus, XmegRaw, mu), sig);
            else
                XmegZ = robust_display_scale(XmegRaw, 'per_channel', 98, [], 1.0);
            end

            %% --------------------------------------------------------------------
            % Time-course panel: selected sensor type, e.g. MAG + ECG
            % ---------------------------------------------------------------------

            try
                tcIdx = select_timecourse_channels(chanLabels, opts.timeCourseSensorType, layout, opts);
            catch ME
                warning('Could not select montage %s. Falling back to mag_ecg.\n%s', ...
                    opts.timeCourseSensorType, ME.message);
                opts.timeCourseSensorType = 'mag_ecg';
                tcIdx = select_timecourse_channels(chanLabels, opts.timeCourseSensorType, layout, opts);
            end

            if isempty(tcIdx)
                warning('No channels found for timeCourseSensorType=%s. Falling back to MEG.', ...
                    opts.timeCourseSensorType);
                tcIdx = megModelIdxLocal;
            end

            % Limit number of traces shown
            if isfield(opts, 'maxTimeCourseChannels') && numel(tcIdx) > opts.maxTimeCourseChannels
                tcIdx = tcIdx(1:opts.maxTimeCourseChannels);
            end

            XtcRaw = single(dataMat(tcIdx, idx));
            tcLabels = chanLabels(tcIdx);

            XtcDisp = robust_display_scale( ...
                XtcRaw, ...
                opts.timeCourseScaleMode, ...
                opts.timeCourseScalePrctile, ...
                opts.timeCourseManualScale, ...
                opts.timeCourseAmpMultiplier);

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

            snapSampleLocal = idx(iPeakPlot);
            eventSampleLocalGfpPeak(state.i) = snapSampleLocal;
            Tfull.gfpPeakSampleLocal(state.i) = double(snapSampleLocal);
            Tfull.gfpPeakTimeSec(state.i) = local_sample_to_event_time_sec(snapSampleLocal, Tfull, state.i, eventSampleLocal(state.i), FsReview);
            Tfull.gfpSnapOffsetMs(state.i) = 1000 .* double(snapSampleLocal - eventSampleLocal(state.i)) ./ FsReview;
            Tfull.gfpSnapUsed(state.i) = logical(state.snapToGfpPeak);

            if state.snapToGfpPeak
                eventPlotX = tPlot(iPeakPlot);
                opts.currentEventPlotX = eventPlotX;
            end

            opts.currentListedEventPlotX = compute_listed_event_plot_positions(c, eventTimeSec);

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
                    axTime, tPlot, XtcDisp, tcLabels, ...
                    state.i, height(Tfull), probTxt, labelTxt, opts);
            catch ME
                warning('Could not plot montage %s. Falling back to MAG.\n%s', ...
                    opts.timeCourseSensorType, ME.message);

                opts.timeCourseSensorType = 'magonly';
                tcIdx = select_timecourse_channels(chanLabels, opts.timeCourseSensorType, layout, opts);

                if isempty(tcIdx)
                    tcIdx = megModelIdxLocal;
                end

                if isfield(opts, 'maxTimeCourseChannels') && numel(tcIdx) > opts.maxTimeCourseChannels
                    tcIdx = tcIdx(1:opts.maxTimeCourseChannels);
                end

                XtcRaw = single(dataMat(tcIdx, idx));
                tcLabels = chanLabels(tcIdx);

                XtcDisp = robust_display_scale( ...
                    XtcRaw, ...
                    opts.timeCourseScaleMode, ...
                    opts.timeCourseScalePrctile, ...
                    opts.timeCourseManualScale, ...
                    opts.timeCourseAmpMultiplier);

                try
                    plot_selected_timecourses( ...
                        axTime, tPlot, XtcDisp, tcLabels, ...
                        state.i, height(Tfull), probTxt, labelTxt, opts);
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
            drawnow;

            %% --------------------------------------------------------------------
            % GFP panel
            % ---------------------------------------------------------------------

            axes(axGfp);
            cla(axGfp);


            plot(tPlot, gfpPlot, 'k', 'LineWidth', 1.2);
            hold on;
            xline(eventPlotX, 'g', 'LineWidth', 1.5, 'HandleVisibility','off');       % candidate/spike time
            xline(tPlot(iPeakPlot), 'r--', 'LineWidth', 1.2, 'HandleVisibility','off'); % local selected-GFP peak
            scatter(tPlot(iPeakPlot), gfpPlot(iPeakPlot), 50, 'r', 'filled', 'HandleVisibility','off');
            scatter(tPlot(iZero), gfpPlot(iZero), 35, 'g', 'filled', 'HandleVisibility','off');
            hold off;

            xlabel(timeAxisLabel);
            ylabel('GFP / normalized energy');

            if ismember('bestGfpRegion', Tfull.Properties.VariableNames) && ...
                    ismember('regionalityScore', Tfull.Properties.VariableNames)
                bestGfpName = char(string(Tfull.bestGfpRegion{state.i}));
                title(sprintf('%s GFP | best=%s | reg=%.2f', ...
                    gfpName, bestGfpName, Tfull.regionalityScore(state.i)), ...
                    'Interpreter','none');
            else
                title(sprintf('%s GFP', gfpName), 'Interpreter','none');
            end

            set(axGfp, 'FontSize', 7);
            grid on;
            drawnow;
            %% --------------------------------------------------------------------
            % Sensor waveform map: only -0.15 to +0.15 sec
            % ---------------------------------------------------------------------
            % Sensor waveform map: only selected MEG sensor type and only -0.15 to +0.15 sec
            try
                mapMask = t >= opts.sensorMapWinSec(1) & t <= opts.sensorMapWinSec(2);

                if ~any(mapMask)
                    warning('sensorMapWinSec has no samples. Using full time window for sensor map.');
                    tMapFull = t;
                    XmapFull = XmegZ;
                else
                    tMapFull = t(mapMask);
                    XmapFull = XmegZ(:, mapMask);
                end

                % Select which MEG channels to show in the sensor map
                mapIdx = select_sensor_map_channels(layout.label, opts.sensorMapSensorType);

                if isempty(mapIdx)
                    warning('No channels found for sensorMapSensorType=%s. Using all MEG channels.', ...
                        opts.sensorMapSensorType);
                    mapIdx = 1:size(XmapFull,1);
                end

                Xmap = XmapFull(mapIdx,:);
                layoutMap = layout;
                layoutMap.label = layout.label(mapIdx);
                layoutMap.pos   = layout.pos(mapIdx,:);

                mapMode = lower(char(string(opts.sensorMapDisplayType)));
                switch mapMode
                    case 'waveforms'
                        plot_sensor_waveform_map_mbrowse(axMap, tMapFull, Xmap, layoutMap, opts);
                        title(axMap, sprintf('Sensor waveform map %.2f to %.2f s', ...
                            opts.sensorMapWinSec(1), opts.sensorMapWinSec(2)));
                    case 'confidence overlay'
                        pOverlay = nan;
                        if ismember('probSpike', Tfull.Properties.VariableNames)
                            pOverlay = double(Tfull.probSpike(state.i));
                        end
                        plot_sensor_confidence_overlay_map(axMap, tMapFull, Xmap, layoutMap, pOverlay, opts);
                    case 'signed topomap'
                        plot_sensor_topomap_at_peak(axMap, XmegZ, layout, iPeak, 'signed', opts);
                    case 'abs topomap'
                        plot_sensor_topomap_at_peak(axMap, XmegZ, layout, iPeak, 'abs', opts);
                    otherwise
                        plot_sensor_waveform_map_mbrowse(axMap, tMapFull, Xmap, layoutMap, opts);
                        title(axMap, sprintf('Sensor waveform map %.2f to %.2f s', ...
                            opts.sensorMapWinSec(1), opts.sensorMapWinSec(2)));
                end
            catch ME
                axes(axMap);
                cla(axMap);
                text(0.5, 0.5, sprintf('Sensor map skipped\n%s', ME.message), ...
                    'HorizontalAlignment','center', ...
                    'VerticalAlignment','middle', ...
                    'Interpreter','none', ...
                    'FontSize',8);
                axis(axMap, 'off');
                warning('Sensor map plotting failed, but time courses/GFP should still display.\n%s', ME.message);
            end

            % drawnow;
            updateProbabilityNavigator();
            updateReviewNavigator();
            drawnow;

        catch ME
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
    function createReviewNavigator()

        delete(findall(navigatorPanel, 'Type', 'uitable'));
        delete(findall(navigatorPanel, 'Type', 'axes'));
        delete(findall(navigatorPanel, 'Type', 'uicontrol'));

        % Probability bar plot, top of navigator panel
        % if isfield(opts, 'showProbabilityNavigator') && opts.showProbabilityNavigator
        %     probAx = axes('Parent', navigatorPanel, ...
        %         'Units','normalized', ...
        %         'Position', opts.probNavigatorAxesPosition);
        % end

        % Instruction text and AutoFB filter
        instructionPos = [0.03 0.925 0.34 0.045];
        filterLabelPos = [0.39 0.932 0.12 0.035];
        filterDropPos  = [0.51 0.930 0.27 0.045];
        exportButtonPos = [0.80 0.930 0.16 0.045];

        uicontrol('Parent', navigatorPanel, ...
            'Style','text', ...
            'String','Click row/bar to jump', ...
            'Units','normalized', ...
            'Position', instructionPos, ...
            'BackgroundColor','w', ...
            'FontWeight','bold', ...
            'HorizontalAlignment','left');

        uicontrol('Parent', navigatorPanel, ...
            'Style','text', ...
            'String','AutoFB', ...
            'Units','normalized', ...
            'Position', filterLabelPos, ...
            'BackgroundColor','w', ...
            'HorizontalAlignment','right');

        filterOptions = opts.navigatorAutoFbFilterOptions;
        filterValue = find(strcmpi(filterOptions, state.navigatorAutoFbFilter), 1, 'first');
        if isempty(filterValue)
            filterValue = 1;
            state.navigatorAutoFbFilter = filterOptions{1};
        end

        autoFbDropdown = uicontrol('Parent', navigatorPanel, ...
            'Style','popupmenu', ...
            'String', filterOptions, ...
            'Value', filterValue, ...
            'Units','normalized', ...
            'Position', filterDropPos, ...
            'Callback', @onAutoFbFilterChanged);

        uicontrol('Parent', navigatorPanel, ...
            'Style','pushbutton', ...
            'String','Export listed EVE', ...
            'Units','normalized', ...
            'Position', exportButtonPos, ...
            'Callback', @exportListedNavigatorEve);

        % Candidate table
        % navTable = uitable('Parent', navigatorPanel, ...
        %     'Units','normalized', ...
        %     'Position', opts.navigatorTablePosition, ...
        %     'CellSelectionCallback', @onNavigatorSelect);

        uicontrol('Parent', navigatorPanel, ...
            'Style','text', ...
            'String', opts.navigatorHelpText, ...
            'Units','normalized', ...
            'Position', opts.navigatorHelpPosition, ...
            'BackgroundColor','w', ...
            'ForegroundColor', [0.25 0.25 0.25], ...
            'FontSize', opts.navigatorHelpFontSize, ...
            'HorizontalAlignment','left');

        % navTable = uitable('Parent', navigatorPanel, ...
        %     'Units','normalized', ...
        %     'Position', opts.navigatorTablePosition, ...
        %     'FontSize', opts.navigatorTableFontSize, ...
        %     'CellSelectionCallback', @onNavigatorSelect);

        navTable = uitable('Parent', navigatorPanel, ...
            'Units','normalized', ...
            'Position', opts.navigatorTablePosition, ...
            'FontSize', opts.navigatorTableFontSize, ...
            'RowName', [], ...
            'CellSelectionCallback', @onNavigatorSelect);
        installShortcutKeyHandlers();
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
    end

    function updateReviewNavigator()
        if isempty(navTable) || ~ishandle(navTable)
            return;
        end

        N = height(Tfull);
        idxListed = apply_navigator_filter((1:N)', state.navigatorAutoFbFilter);
        state.navigatorListedIdx = idxListed(:);

        D = make_navigator_display_data(idxListed);
        set(navTable, 'Data', D);
        set(navTable, 'ColumnName', {'Idx','Time','Prob','Tpl','TplSug','Topo','Foc','Out','Aid','Flags','AutoFB','Review','Current'});
        set(navTable, 'ColumnEditable', false(1,13));
        set(navTable, 'CellSelectionCallback', @onNavigatorSelect);

        if ~isempty(autoFbDropdown) && ishandle(autoFbDropdown)
            optsList = get(autoFbDropdown, 'String');
            if ischar(optsList), optsList = cellstr(optsList); end
            hit = find(strcmpi(optsList, state.navigatorAutoFbFilter), 1, 'first');
            if ~isempty(hit)
                set(autoFbDropdown, 'Value', hit);
            end
        end

        updateProbabilityNavigator();
        installShortcutKeyHandlers();
    end

    function idxOut = apply_navigator_filter(idxIn, filterName)
        idxOut = idxIn(:);
        if isempty(idxOut)
            return;
        end
        filterName = lower(strtrim(char(string(filterName))));
        if isempty(filterName) || strcmp(filterName, 'all')
            return;
        end

        autoFb = get_string_col(Tfull, {'pseudoLabel','AutoFB','autoFB','automaticFeedback'}, repmat("review", height(Tfull), 1));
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

    function D = make_navigator_display_data(idxListed)
        n = numel(idxListed);
        D = cell(n, 13);
        prob = get_numeric_col(Tfull, {'probSpike','Prob'}, nan(height(Tfull),1));
        tpl = get_numeric_col(Tfull, {'spikeWaveCorr','Tpl'}, nan(height(Tfull),1));
        tplSug = get_string_col(Tfull, {'templateSuggestion','TplSug'}, repmat("", height(Tfull),1));
        topo = get_string_col(Tfull, {'topoRegion','Topo'}, repmat("", height(Tfull),1));
        foc = get_numeric_col(Tfull, {'fieldFocalityScore','Foc'}, nan(height(Tfull),1));
        out = get_numeric_col(Tfull, {'autoSpikeOutlierScore','Out'}, nan(height(Tfull),1));
        aid = get_numeric_col(Tfull, {'reviewAidScore','Aid'}, nan(height(Tfull),1));
        flags = get_string_col(Tfull, {'reviewFlags','Flags'}, repmat("", height(Tfull),1));
        autoFb = get_string_col(Tfull, {'pseudoLabel','AutoFB','autoFB','automaticFeedback'}, repmat("review", height(Tfull),1));

        for rr = 1:n
            ii = idxListed(rr);
            D{rr,1} = ii;
            D{rr,2} = format_nav_number(get_current_event_time_sec(Tfull, ii, eventSampleLocal(ii), FsReview), 2);
            D{rr,3} = format_nav_number(prob(ii), 2);
            D{rr,4} = format_nav_number(tpl(ii), 2);
            D{rr,5} = char(tplSug(ii));
            D{rr,6} = char(topo(ii));
            D{rr,7} = format_nav_number(foc(ii), 2);
            D{rr,8} = format_nav_number(out(ii), 1);
            D{rr,9} = format_nav_number(aid(ii), 2);
            D{rr,10} = char(flags(ii));
            D{rr,11} = char(autoFb(ii));
            D{rr,12} = label_to_text(Tfull.reviewLabel(ii));
            if ii == state.i
                D{rr,13} = '<-- Current';
            else
                D{rr,13} = '';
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
        plotCurrent();
        updateReviewNavigator();
        drawnow;
    end

    function exportListedNavigatorEve(~, ~)
        if ~isfield(state, 'navigatorListedIdx') || isempty(state.navigatorListedIdx)
            updateReviewNavigator();
        end
        if ~isfield(state, 'navigatorListedIdx') || isempty(state.navigatorListedIdx)
            fprintf('No listed navigator events to export.\n');
            return;
        end
        idxListed = state.navigatorListedIdx(:);
        Tlisted = Tfull(idxListed,:);
        eventListed = eventSampleLocal(idxListed);
        listLabel = regexprep(lower(char(string(state.navigatorAutoFbFilter))), '[^a-z0-9]+', '_');
        try
            listedFile = export_listed_eve_file(Tlisted, eventListed, rawFile, FsReview, ...
                opts.reviewedSpikeCode, opts.reviewedNoSpikeCode, opts.listedEventCode, outMat, listLabel);
            fprintf('Exported listed navigator EVE:\n%s\n', listedFile);
        catch ME
            warning('Could not export listed navigator EVE.\n%s', ME.message);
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
    function updateProbabilityNavigator()

        if ~isempty(probAx) && isvalid(probAx)
            drawProbabilityBar(probAx);
        end

        if ~isempty(probFigAx) && isvalid(probFigAx)
            drawProbabilityBar(probFigAx);
        end
    end

    function openProbabilityPlot()

        if isempty(probFig) || ~isvalid(probFig)
            probFig = figure('Name', sprintf('Spike probability: %s', step6Base), ...
                'Color','w', ...
                'Units','normalized', ...
                'Position',[0.12 0.12 0.76 0.28], ...
                'WindowKeyPressFcn',@onKey, ...
                'CloseRequestFcn',@closeProbabilityPlot);

            probFigAx = axes('Parent', probFig, ...
                'Units','normalized', ...
                'Position',[0.055 0.20 0.925 0.68]);
        else
            figure(probFig);
        end

        drawProbabilityBar(probFigAx);
        installShortcutKeyHandlers();
    end

    function closeProbabilityPlot(src, ~)
        if nargin >= 1 && isvalid(src)
            delete(src);
        end
        probFig = [];
        probFigAx = [];
listedMarkersCheckbox = [];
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
        oldWin = opts.reviewWinSec;
        startSec = str2double(get(winStartEdit, 'String'));
        endSec = str2double(get(winEndEdit, 'String'));
        if isnan(startSec) || isnan(endSec) || startSec >= endSec || startSec > -0.001 || endSec < 0.001
            warning('Review window must be start < 0 and end > 0 seconds, e.g. -0.75 and 0.75.');
            opts.reviewWinSec = oldWin;
            updateReviewWindowEdits();
            return;
        end
        maxWinSec = 10;
        if abs(startSec) > maxWinSec || abs(endSec) > maxWinSec
            warning('Review window is limited to +/- %.1f seconds for display speed.', maxWinSec);
            opts.reviewWinSec = oldWin;
            updateReviewWindowEdits();
            return;
        end
        opts.reviewWinSec = [startSec endSec];
        opts.sensorMapWinSec(1) = max(opts.sensorMapWinSec(1), opts.reviewWinSec(1));
        opts.sensorMapWinSec(2) = min(opts.sensorMapWinSec(2), opts.reviewWinSec(2));
        if opts.sensorMapWinSec(1) >= opts.sensorMapWinSec(2)
            opts.sensorMapWinSec = opts.reviewWinSec;
        end
        updateReviewWindowEdits();
        updateSensorMapWindowEdits();
        fprintf('Review display window changed to %.3f to %.3f sec.\n', opts.reviewWinSec(1), opts.reviewWinSec(2));
        plotCurrent();
        drawnow;
    end

    function updateReviewWindowEdits()
        if ~isempty(winStartEdit) && ishandle(winStartEdit)
            set(winStartEdit, 'String', sprintf('%.2f', opts.reviewWinSec(1)));
        end
        if ~isempty(winEndEdit) && ishandle(winEndEdit)
            set(winEndEdit, 'String', sprintf('%.2f', opts.reviewWinSec(2)));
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
        idxListed = idxListed(:);
        idxListed = idxListed(idxListed >= 1 & idxListed <= numel(eventSampleLocal));
        if isempty(idxListed)
            return;
        end
        samples = eventSampleLocal(idxListed);
        if isfield(state, 'snapToGfpPeak') && state.snapToGfpPeak && exist('eventSampleLocalGfpPeak', 'var')
            snapSamples = eventSampleLocalGfpPeak(idxListed);
            good = isfinite(snapSamples) & snapSamples > 1;
            samples(good) = snapSamples(good);
        end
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

    function onSnapGfpCheckbox(src, ~)
        state.snapToGfpPeak = logical(get(src, 'Value'));
        if ismember('gfpSnapUsed', Tfull.Properties.VariableNames) && state.i >= 1 && state.i <= height(Tfull)
            Tfull.gfpSnapUsed(state.i) = state.snapToGfpPeak;
        end
        plotCurrent();
        updateReviewNavigator();
        drawnow;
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

        state.i = round(newIdx);
        plotCurrent();
        updateReviewNavigator();
    end


    function jumpToNextUnreviewed()

        N = height(Tfull);
        allIdx = (1:N)';

        idx = find(isnan(Tfull.reviewLabel) & allIdx > state.i, 1, 'first');

        % wrap around
        if isempty(idx)
            idx = find(isnan(Tfull.reviewLabel), 1, 'first');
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

        if direction > 0
            idx = find(Tfull.reviewLabel == labelValue & allIdx > state.i, 1, 'first');

            % wrap around
            if isempty(idx)
                idx = find(Tfull.reviewLabel == labelValue, 1, 'first');
            end
        else
            idx = find(Tfull.reviewLabel == labelValue & allIdx < state.i, 1, 'last');

            % wrap around
            if isempty(idx)
                idx = find(Tfull.reviewLabel == labelValue, 1, 'last');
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

        if state.i < height(Tfull)
            state.i = state.i + 1;
        end

        plotCurrent();
        updateReviewNavigator();
        drawnow;

    end


    function goBack()
        state.i = max(1, state.i - 1);
        plotCurrent();
        updateReviewNavigator();
        drawnow;
    end


    function goNext()
        state.i = min(height(Tfull), state.i + 1);
        plotCurrent();
        updateReviewNavigator();
        drawnow;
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
        if isfield(state, 'snapToGfpPeak') && state.snapToGfpPeak
            ensure_gfp_snap_for_rows(rowIdx);
            snapSamples = eventSampleLocalGfpPeak(rowIdx);
            good = isfinite(snapSamples) & snapSamples > 1;
            samples(good) = snapSamples(good);
        end
        samples = round(samples);
    end


    function ensure_gfp_snap_for_rows(rowIdx)

        rowIdx = unique(rowIdx(:));
        rowIdx = rowIdx(rowIdx >= 1 & rowIdx <= height(Tfull));

        for rr = 1:numel(rowIdx)
            ii = rowIdx(rr);

            if isfinite(Tfull.gfpPeakSampleLocal(ii)) && eventSampleLocalGfpPeak(ii) > 1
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
            Tfull.gfpPeakTimeSec(ii) = local_sample_to_event_time_sec(snap0, Tfull, ii, eventSampleLocal(ii), FsReview);
            Tfull.gfpSnapOffsetMs(ii) = 1000 .* double(snap0 - eventSampleLocal(ii)) ./ FsReview;
            Tfull.gfpSnapUsed(ii) = logical(state.snapToGfpPeak);
        end
    end


    function saveReview()

        eventSampleLocalExport = get_export_event_samples((1:height(Tfull))');
        exportEventTimeSec = nan(height(Tfull),1);
        for iiExport = 1:height(Tfull)
            exportEventTimeSec(iiExport) = local_sample_to_event_time_sec(eventSampleLocalExport(iiExport), Tfull, iiExport, eventSampleLocal(iiExport), FsReview);
        end
        Tfull.exportEventSampleLocal = eventSampleLocalExport(:);
        Tfull.exportEventTimeSec = exportEventTimeSec;
        if state.snapToGfpPeak
            Tfull.exportTimeSource = repmat({'gfp_peak'}, height(Tfull), 1);
        else
            Tfull.exportTimeSource = repmat({'model_candidate'}, height(Tfull), 1);
        end
        Treviewed = Tfull;

        save(outMat, ...
            'Treviewed','eventSampleLocal','eventSampleLocalGfpPeak','eventSampleLocalExport','opts','opts6','rawFile','FsReview','chanLabels', ...
            '-v7.3');

        writetable(Treviewed, outCsv);
        writetable(Treviewed, outXlsx);

        if isfield(opts, 'exportReviewedEve') && opts.exportReviewedEve

            reviewedEveFile = export_reviewed_eve_file( ...
                Treviewed, eventSampleLocalExport, rawFile, FsReview, ...
                opts.reviewedSpikeCode, opts.reviewedNoSpikeCode, outMat);

            fprintf('Saved reviewed EVE file:\n%s\n', reviewedEveFile);
        end

        nReviewed = sum(~isnan(Treviewed.reviewLabel));
        nSpike = sum(Treviewed.reviewLabel == 1);
        nNo = sum(Treviewed.reviewLabel == 0);

        fprintf('\nSaved review:\n%s\n%s\n%s\n', outMat, outCsv, outXlsx);
        fprintf('Reviewed: %d/%d | Spike=%d | No-spike=%d\n', ...
            nReviewed, height(Treviewed), nSpike, nNo);
    end


    function openMbrowse()

        % Save current review first, including reviewed .mat/.csv/.xlsx
        saveReview();

        fprintf('\nLaunching mbrowse for raw FIF:\n%s\n', rawFile);

        % If you are also exporting reviewed EVE files, print the likely file path
        [outDirTmp, outBaseTmp, ~] = fileparts(outMat);
        reviewedEveFile = fullfile(outDirTmp, [outBaseTmp '_reviewed_1111_2222.eve']);

        if isfile(reviewedEveFile)
            fprintf('Reviewed EVE file available:\n%s\n', reviewedEveFile);
        else
            fprintf('Reviewed EVE file not found yet. If needed, save/export reviewed EVE first.\n');
        end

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

        if exist('probFig','var') && ~isempty(probFig) && isvalid(probFig)
            delete(probFig);
            probFig = [];
            probFigAx = [];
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

    function onKey(~, event)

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

    cfg = [];
    cfg.dataset = rawFile;
    cfg.continuous = 'yes';
    cfg.channel = 'MEG';

    if opts.matchStep6Bandpass && isfield(opts6, 'useBandpass') && opts6.useBandpass
        cfg.bpfilter   = 'yes';
        cfg.bpfreq     = opts6.bpFreq;
        cfg.bpfilttype = 'but';
        cfg.bpfiltord  = opts6.bpOrder;
        cfg.bpfiltdir  = 'twopass';
    end

    data = ft_preprocessing(cfg);
end

Fs = data.fsample;
dataMat = data.trial{1};
chanLabels = data.label(:);
end

function eventSampleLocal = get_candidate_local_samples(Tfull, Fs, fs_hdr, first_samp)

names = Tfull.Properties.VariableNames;

if ismember('refinedSampleLocal', names)
    eventSampleLocal = round(double(Tfull.refinedSampleLocal(:)));

elseif ismember('modelCenterSampleLocal', names)
    eventSampleLocal = round(double(Tfull.modelCenterSampleLocal(:)));

elseif ismember('eventSample', names)
    eventSampleAbs = double(Tfull.eventSample(:));
    eventSampleLocal = round((eventSampleAbs - first_samp) ./ fs_hdr .* Fs) + 1;

elseif ismember('sample', names)
    eventSampleAbs = double(Tfull.sample(:));
    eventSampleLocal = round((eventSampleAbs - first_samp) ./ fs_hdr .* Fs) + 1;

elseif ismember('eventTimeSec', names)
    eventTimeAbs = double(Tfull.eventTimeSec(:));
    eventTimeRel = eventTimeAbs - first_samp ./ fs_hdr;
    eventSampleLocal = round(eventTimeRel .* Fs) + 1;

elseif ismember('time_sec', names)
    eventTimeAbs = double(Tfull.time_sec(:));
    eventTimeRel = eventTimeAbs - first_samp ./ fs_hdr;
    eventSampleLocal = round(eventTimeRel .* Fs) + 1;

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

chInfo = get_channel_groups(chanLabels);

nPre  = round(abs(opts.reviewWinSec(1)) * FsReview);
nPost = round(abs(opts.reviewWinSec(2)) * FsReview);

fprintf('Computing review-support scores for %d candidates...\n', N);

for ii = 1:N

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
    [fieldFocalityScore(ii), fieldExtentFrac(ii), fieldActiveSensorCount(ii)] = compute_field_focality_score(amp);
    signedAmp = double(XmegZ(:, iPeak));
    [topoRegion{ii}, topoRegionScore(ii), topoLaterality(ii), topoAP(ii), topoActiveSensorCount(ii), topoExtentFrac(ii)] = classify_signed_topomap_region(signedAmp, layout, opts);
    [sharpnessRaw(ii), sharpnessWidthMs(ii)] = compute_sharpness_raw(gfp, iPeak, FsReview);
    [waveKurtosisRaw(ii), gfpKurtosisRaw(ii)] = compute_kurtosis_raw(XmegZ, gfp, iPeak, t);
    [artifactPenalty(ii), singleChannelPenalty(ii), ecgCorrScore(ii), eogCorrScore(ii)] = compute_artifact_penalty(XmegZ, gfp, iPeak, dataMat, idx, chInfo);
    [bestGfpRegion(ii), regionalityScore(ii)] = summarize_regional_gfp(regionGfp, regionNames, peakMask);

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
[Tfull.pseudoLabel, Tfull.feedbackWeight] = assign_automatic_feedback_labels( ...
    modelProb, Tfull.spikeScore, Tfull.artifactScore, Tfull.reviewLabel);
Tfull.reviewFlags = cellstr(make_review_flags( ...
    Tfull.spatialClusterScore, Tfull.sharpnessScore, Tfull.sharpnessWidthMs, ...
    Tfull.artifactPenalty, Tfull.singleChannelPenalty, Tfull.ecgCorrScore, Tfull.eogCorrScore));

fprintf('Review-support scores added: spatialClusterScore, sharpnessScore, sharpnessWidthMs, artifactPenalty, spikeScore, artifactScore, pseudoLabel, feedbackWeight, reviewAidScore, reviewFlags, spikeWaveCorr, templateSuggestion, fieldFocalityScore, kurtosisScore, topoRegion.\n');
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

function [pseudoLabel, feedbackWeight] = assign_automatic_feedback_labels(modelProb, spikeScore, artifactScore, reviewLabel)

N = numel(modelProb);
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

    if isfinite(p) && isfinite(s) && isfinite(a) && p >= 0.85 && s >= 0.70 && a <= 0.30
        pseudoLabel(ii) = "auto-spike";
        feedbackWeight(ii) = 0.50;
    elseif isfinite(p) && isfinite(s) && isfinite(a) && p >= 0.70 && (s <= 0.35 || a >= 0.60)
        pseudoLabel(ii) = "hard-FP";
        feedbackWeight(ii) = 0.50;
    elseif isfinite(p) && isfinite(s) && p <= 0.10 && s <= 0.30
        pseudoLabel(ii) = "auto-no-spike";
        feedbackWeight(ii) = 0.50;
    else
        pseudoLabel(ii) = "review";
        feedbackWeight(ii) = 0.0;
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
labelText = 'MEG time (s)';
end

function plot_selected_timecourses(ax, t, Xdisp, labels, iEvent, nEvents, probTxt, labelTxt, opts)

axes(ax);
cla(ax);

nShow = size(Xdisp,1);
offset = opts.timeCourseOffset;

yBase = zeros(nShow,1);

hold on;

for kk = 1:nShow

    yBase(kk) = offset*(nShow-kk);
    y = Xdisp(kk,:) + yBase(kk);

    lab = upper(string(labels{kk}));

    if contains(lab, "ECG")
        plot(t, y, 'r', 'LineWidth', 1.0);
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

if isfield(opts, 'currentEventPlotX') && ~isempty(opts.currentEventPlotX)
    xEvent = opts.currentEventPlotX;
else
    xEvent = 0;
end
xline(xEvent, 'g', 'LineWidth', 1.5);

hold off;

if isfield(opts, 'currentTimeAxisLabel') && ~isempty(opts.currentTimeAxisLabel)
    xlabel(opts.currentTimeAxisLabel);
else
    xlabel('Time around event (s)');
end
ylabel(sprintf('%s channels', opts.timeCourseSensorType));

title(sprintf('Event %d/%d%s | label=%s | %s', ...
    iEvent, nEvents, probTxt, labelTxt, opts.timeCourseSensorType), ...
    'Interpreter','none');

grid on;
axis tight;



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
        samp = round((eventSampleLocalListed(ii)-1) ./ FsReview .* fs_hdr) + first_samp;
    elseif ismember('eventSample', Tlisted.Properties.VariableNames)
        samp = round(Tlisted.eventSample(ii));
    elseif ismember('sample', Tlisted.Properties.VariableNames)
        samp = round(Tlisted.sample(ii));
    else
        samp = first_samp;
    end

    if ii <= numel(eventSampleLocalListed) && isfinite(eventSampleLocalListed(ii))
        tRel = double(eventSampleLocalListed(ii)-1) ./ FsReview;
        tsec = tRel + first_samp ./ fs_hdr;
    elseif ismember('eventTimeSec', Tlisted.Properties.VariableNames)
        tsec = Tlisted.eventTimeSec(ii);
    elseif ismember('time_sec', Tlisted.Properties.VariableNames)
        tsec = Tlisted.time_sec(ii);
    else
        tsec = first_samp ./ fs_hdr;
    end

    fprintf(fid, '%d\t%f\t%d\t%d\n', round(samp), tsec, 0, code);
end

fprintf('Listed EVE contents: listed=%d, reviewed spike=%d, reviewed no-spike=%d, unreviewed/listed-code=%d\n', ...
    nListed, nSpike, nNoSpike, nUnreviewed);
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

    % Prefer absolute sample/time from Step 6 table if present
    if ii <= numel(eventSampleLocal) && isfinite(eventSampleLocal(ii))
        samp = round((eventSampleLocal(ii)-1) ./ FsReview .* fs_hdr) + first_samp;
    elseif ismember('eventSample', Treviewed.Properties.VariableNames)
        samp = round(Treviewed.eventSample(ii));
    else
        samp = first_samp;
    end

    if ii <= numel(eventSampleLocal) && isfinite(eventSampleLocal(ii))
        tRel = double(eventSampleLocal(ii)-1) ./ FsReview;
        tsec = tRel + first_samp ./ fs_hdr;
    elseif ismember('eventTimeSec', Treviewed.Properties.VariableNames)
        tsec = Treviewed.eventTimeSec(ii);
    else
        tsec = first_samp ./ fs_hdr;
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


