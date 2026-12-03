% =========================================================================
% MaxFilter Preprocessing and Quality Control
%
% Author:  Vahab Youssof Zadeh
% Updated: 11/23/2026
%
% Interactive launcher for MaxFilter processing and quality control (QC).
%
% Processing modes:
%   1) tSSS                    - Temporal signal-space separation
%   2) tSSS + trans            - tSSS with reference head-position alignment
%   3) tSSS + trans + movecomp - tSSS with alignment and movement compensation
%   4) tSSS + movecomp         - tSSS with movement compensation
%
% Preparation:
%   Place the original raw FIF recordings in <sessionDir>/orig/.
%   Keep empty-room recordings outside orig/.
%   Enter the parent session folder when prompted.
%
% Modes 2 and 3 require a baseline FIF file in orig/.
% Modes 3 and 4 require usable cHPI data for movement compensation.
% =========================================================================

clc; clear; close all;

addpath('/MEG_data/MCW_pipeline/Preprocess/maxfilter_for_reseach_data/func/');

fprintf('\n============================================================\n');
fprintf('       MAXFILTER PREPROCESSING AND QUALITY CONTROL\n');
fprintf('============================================================\n\n');

fprintf('Before starting\n');
fprintf('  1. Create an orig folder inside your session folder.\n');
fprintf('  2. Copy the original raw FIF recordings into orig/.\n');
fprintf('  3. Keep empty-room recordings outside orig/.\n');
fprintf('  4. Enter the parent session folder when prompted.\n\n');

fprintf('Example folder structure\n');
fprintf('  /MEG_data/neuro-data/tacs_stroke/test_test/260202/\n');
fprintf('      orig/\n');
fprintf('          recording_run1_cHPI_raw.fif\n');
fprintf('          recording_run2_cHPI_raw.fif\n\n');

fprintf('For this example, enter\n');
fprintf('  /MEG_data/neuro-data/tacs_stroke/test_test/260202\n\n');

fprintf('Modes 2 and 3 require a baseline FIF filename from orig/.\n');
fprintf('Modes 3 and 4 require usable cHPI data.\n');
fprintf('============================================================\n\n');

% -------------------------------------------------------------------------
% Enter session folder
% -------------------------------------------------------------------------
disp('---');
disp('Enter the session/data folder:');
disp('Example: /MEG_data/neuro-data/tacs_stroke/test_test/260202');
sessionDir = strtrim(input('Session folder: ', 's'));

if isempty(sessionDir)
    error('Session folder was not provided.');
end

if exist(sessionDir, 'dir') ~= 7
    error('Session folder not found: %s', sessionDir);
end

origDir = fullfile(sessionDir, 'orig');
if exist(origDir, 'dir') ~= 7
    error('orig folder not found: %s', origDir);
end

disp('Select preprocessing mode:');
disp('  1 = tSSS');
disp('  2 = tSSS + trans');
disp('  3 = tSSS + trans + movecomp');
disp('  4 = tSSS + movecomp');
modeID = input('Mode: ');

baselineFile = '';

switch modeID
    case 1
        bashScript = '/MEG_data/MCW_pipeline/Preprocess/maxfilter_for_reseach_data/neo/neo_preProc_maxfilter.sh';
        tsssDir    = fullfile(sessionDir, 'tsss');
        
    case 2
        bashScript = '/MEG_data/MCW_pipeline/Preprocess/maxfilter_for_reseach_data/neo/neo_preProc_maxfilter_trans.sh';
        tsssDir    = fullfile(sessionDir, 'tsss_tans');
        
        disp('---');
        disp('Enter the baseline FIF file used for transformation (-trans):');
        disp('Example: mcwa117_pSTM_run1_raw.fif');
        baselineFile = strtrim(input('Baseline FIF file: ', 's'));
        
        if isempty(baselineFile)
            error('Baseline FIF file was not provided.');
        end
        
    case 3
        bashScript = '/MEG_data/MCW_pipeline/Preprocess/maxfilter_for_reseach_data/neo/neo_preProc_maxfilter_trans_movecomp.sh';
        tsssDir    = fullfile(sessionDir, 'tsss_trans_mvcomp');
        
        disp('---');
        disp('Enter the baseline FIF file used for transformation (-trans):');
        disp('Example: mcwa117_pSTM_run1_raw.fif');
        baselineFile = strtrim(input('Baseline FIF file: ', 's'));
        
        if isempty(baselineFile)
            error('Baseline FIF file was not provided.');
        end
        
    case 4
        bashScript = ['/MEG_data/MCW_pipeline/Preprocess/' ...
            'maxfilter_for_reseach_data/neo/' ...
            'neo_preProc_maxfilter_movecomp.sh'];
        
        tsssDir = fullfile(sessionDir, 'tsss_mvcomp');
        
    otherwise
        error('Invalid mode. Please choose 1, 2, 3, or 4.');
        
end

% -------------------------------------------------------------------------
% Checks
% -------------------------------------------------------------------------
if exist(bashScript, 'file') ~= 2
    error('Bash script not found: %s', bashScript);
end

if ~isempty(baselineFile)
    baselinePath = fullfile(origDir, baselineFile);
    if exist(baselinePath, 'file') ~= 2
        error('Baseline FIF file not found in orig/: %s', baselinePath);
    end
else
    baselinePath = '';
end

logDir = fullfile(sessionDir, 'pipeline_logs');

fprintf('\nStarting MaxFilter pipeline...\n');
fprintf('Session folder : %s\n', sessionDir);
fprintf('orig folder    : %s\n', origDir);
fprintf('Mode           : %d\n', modeID);
fprintf('Output folder  : %s\n', tsssDir);
fprintf('Bash script    : %s\n', bashScript);

if ~isempty(baselinePath)
    fprintf('Baseline file  : %s\n', baselinePath);
else
    fprintf('Baseline file  : not required\n');
end
fprintf('\n');

% -------------------------------------------------------------------------
% Run pipeline
% -------------------------------------------------------------------------
Summary = runmaxfilter(sessionDir, baselinePath, bashScript, tsssDir, logDir);

fprintf('\nPipeline finished.\n');
disp('Summary output:');
disp(Summary);

QC = maxfilter_qc(sessionDir, origDir, tsssDir, logDir, modeID);

fprintf('\nQC summary:\n');
disp(QC.table);

qcFile = fullfile(logDir, 'maxfilter_QC_summary.csv');
writetable(QC.table, qcFile);
fprintf('QC table saved: %s\n', qcFile);

