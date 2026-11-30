clear,
clc

%%
% % See which copies MATLAB currently finds.
% which Pipe_meta_Audit4 -all
% 
% % % Locate the folder containing the new runner.
% releaseDir = fileparts(which('run_audit_inventory'));
% % assert(~isempty(releaseDir), 'Add the extracted v4.1 folder to the MATLAB path.');
% 
% % Confirm this folder contains the updated main function.
% auditFile = fullfile(releaseDir, 'Pipe_meta_Audit4.m');
% assert(isfile(auditFile) && ...
%     contains(fileread(auditFile), 'd.modelPlanFile'), ...
%     'This folder needs the updated Pipe_meta_Audit4.m from the v4.1 ZIP.');
% 
% % Use the new folder and clear cached function definitions.
% cd(releaseDir);
% addpath(releaseDir, '-begin');
% clear Pipe_meta_Audit4 META_Audit4_Inventory
% clear test_Pipe_meta_Audit4 test_META_Audit4_Inventory
% rehash

which Pipe_meta_Audit4
test_Pipe_meta_Audit4
test_META_Audit4_Inventory
run_audit_inventory