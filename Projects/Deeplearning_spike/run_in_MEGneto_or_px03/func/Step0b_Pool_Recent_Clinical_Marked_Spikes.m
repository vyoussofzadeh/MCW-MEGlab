function outDir = Step0b_Pool_Recent_Clinical_Marked_Spikes(optsIn)
% Inventory/pool BDIP-backed clinical marks and generate onset QA plots.
% The Python helper reads both event FIFs named '-annot.fif' and true MNE
% annotation FIFs. The pool is pending QC and is not fed to training.
% The Python helper can be beside this file or in the sibling func_py
% folder. Set optsIn.helperFile to select a specific Python file.

if nargin<1 || isempty(optsIn)
    optsIn = struct();
end
if ispc
    megRoot = 'Z:\';
    opts.pythonExe = 'python';
else
    megRoot = '/MEG_data';
    opts.pythonExe = '/usr/local/Anaconda/bin/python';
end
opts.clinicalRoot = fullfile(megRoot,'epilepsy');
opts.endDate = datestr(datetime('today'),'yyyy-mm-dd');
opts.startDate = datestr(datetime('today')-calmonths(3),'yyyy-mm-dd');
opts.manojDatasetFile = fullfile(megRoot,'AHW_SpikeAnalysis','Processed', ...
    'Spike-NoSpike_Mat_files_candidateRejected', ...
    'dataset_DL_ready_candidateRejected_ManojOnly_win_m250_p500_bp5_50.mat');
opts.outDir = fullfile(megRoot,'AHW_SpikeAnalysis','Processed', ...
    'ClinicalMarkedSpikes',['BDIP_' datestr(now,'yyyymmdd_HHMMSS')]);
opts.auditFile = '';
opts.helperFile = '';
opts.qaRuns = 3;
opts.qaPerRun = 2;
fields = fieldnames(optsIn);
for ii = 1:numel(fields)
    opts.(fields{ii}) = optsIn.(fields{ii});
end
auditFile = string(opts.auditFile);
assert(isscalar(auditFile) && ~ismissing(auditFile),'Supply one audit CSV path.');
useAudit = strlength(strtrim(auditFile))>0;
helperFile = string(opts.helperFile);
assert(isscalar(helperFile) && ~ismissing(helperFile),'Supply one Python helper path.');
if strlength(strtrim(helperFile))==0
    here = fileparts(mfilename('fullpath'));
    name = 'Step0b_Pool_Recent_Clinical_Marked_Spikes.py';
    locations = [string(fullfile(here,name)), ...
        string(fullfile(fileparts(here),'func_py',name))];
    available = locations(isfile(locations));
    if useAudit
        available = available(arrayfun(@(p) contains(fileread(char(p)),'--audit-file'),available));
    end
    assert(~isempty(available), ...
        ['No compatible Step0b Python helper was found. Looked in:\n%s\n%s\n' ...
        'Use the updated Python helper for audited pooling, or set opts.helperFile.'], ...
        char(locations(1)),char(locations(2)));
    helperFile = available(1);
end
assert(isfile(helperFile),'Python helper not found:\n%s',char(helperFile));
assert(isfolder(opts.clinicalRoot),'Clinical folder not found:\n%s',opts.clinicalRoot);
assert(isfile(opts.manojDatasetFile),'Manoj dataset not found:\n%s',opts.manojDatasetFile);
command = sprintf(['"%s" -u "%s" --root "%s" --out "%s" ', ...
    '--start-date %s --end-date %s --manoj-dataset "%s" ', ...
    '--qa-runs %d --qa-per-run %d'], ...
    opts.pythonExe,char(helperFile),opts.clinicalRoot,opts.outDir, ...
    opts.startDate,opts.endDate,opts.manojDatasetFile,opts.qaRuns,opts.qaPerRun);
fprintf('Step0b Python helper: %s\n',char(helperFile));
if useAudit
    assert(contains(fileread(char(helperFile)),'--audit-file'), ...
        'The selected Step0b Python helper does not support --audit-file. Use the updated copy.');
    assert(isfile(auditFile),'Clinical audit CSV not found:\n%s',char(auditFile));
    command = sprintf('%s --audit-file "%s"',command,char(auditFile));
    fprintf('Pooling clinical marks from the selected audit CSV.\n');
else
    fprintf('Pooling clinical marks from %s through %s.\n',opts.startDate,opts.endDate);
end
status = system(command);
if status~=0
    error('Clinical marked-event pooling failed. See the Python error above.');
end
outDir = opts.outDir;
fprintf('\nClinical event pool and onset QA:\n%s\n',outDir);
fprintf('Review onset_QA PNGs and onset_QA_review_queue.csv before training.\n');
end
