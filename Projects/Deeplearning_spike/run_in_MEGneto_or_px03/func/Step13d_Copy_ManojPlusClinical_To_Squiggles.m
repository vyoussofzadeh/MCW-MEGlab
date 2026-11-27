function Step13d_Copy_ManojPlusClinical_To_Squiggles(optsIn)
% Copy the completed augmented dataset and its clinical training code.
% To update code (including the viewer) after the dataset was copied:
%   Step13d_Copy_ManojPlusClinical_To_Squiggles(struct('codeOnly',true))
if nargin<1 || isempty(optsIn), optsIn = struct(); end
if ispc, megRoot = 'Z:\'; else, megRoot = '/MEG_data'; end
opts.datasetFile = fullfile(megRoot,'AHW_SpikeAnalysis','Processed','ClinicalMarkedSpikes', ...
    'dataset_DL_ready_ManojPlusClinical_win_m250_p500_bp5_50.mat');
opts.destination = 'vyoussofzadeh@squiggles.rcc.mcw.edu:/data/MEG/Research/SpikeDetection/DL_model/';
opts.codeOnly = false; % true updates scripts without recopying the dataset
opts.verifyTransfers = true; % one remote SHA-256 check after the batch copy
opts.batchPlanFile = fullfile(megRoot,'AHW_SpikeAnalysis','Processed','ClinicalMarkedSpikes', ...
    'ManojPlusClinical_SourcePatient_BatchPlan_v1.mat');
opts.freshBatchPlanFile = fullfile(megRoot,'AHW_SpikeAnalysis','Processed','ClinicalMarkedSpikes', ...
    'ManojPlusClinical_SourcePatient_BatchPlan_40Epochs_v1.mat');
fields = fieldnames(optsIn);
for ii = 1:numel(fields), opts.(fields{ii}) = optsIn.(fields{ii}); end
sourceDir = fileparts(mfilename('fullpath'));
codeFiles = {fullfile(sourceDir,'Step13c_FineTune_ManojPlusClinical_CNN.m'), ...
    fullfile(sourceDir,'run_Step13c_ManojPlusClinical_FineTune_On_Squiggles.m'), ...
    fullfile(sourceDir,'Step13e_Compare_Manoj_vs_ClinicalFineTune.m'), ...
    fullfile(sourceDir,'Step13f_Inspect_ManojPlusClinical_Epochs.m'), ...
    fullfile(sourceDir,'Step13g_Validate_SourcePatient_BatchPlan.m'), ...
    fullfile(sourceDir,'run_Step13g_ManojClinical_SourcePatientBalanced.m'), ...
    fullfile(sourceDir,'Step13h_Compare_Manoj_vs_SourcePatientBalanced.m'), ...
    fullfile(sourceDir,'run_Step13i_ManojClinical_FromScratch.m'), ...
    fullfile(sourceDir,'Step13j_Compare_Manoj_vs_FreshCombined.m'), ...
    fullfile(sourceDir,'Step13d_Copy_ManojPlusClinical_To_Squiggles.m')};
plans = {opts.batchPlanFile,opts.freshBatchPlanFile};
if opts.codeOnly, files = [codeFiles,plans];
else, files = [{opts.datasetFile},codeFiles,plans]; end
for ii = 1:numel(files), assert(isfile(files{ii}),'Missing file:\n%s',files{ii}); end
if ~opts.codeOnly
    B = load(opts.datasetFile,'buildInfo');
    assert(isfield(B,'buildInfo') && B.buildInfo.nClinicalTrain>0 && ...
        B.buildInfo.clinicalQCConfirmed,'Expected a completed, QC-confirmed Step13b dataset.');
end
assert(~isempty(strfind(fileread(codeFiles{1}),'clinical_finetune_pretrained_baseline_v1')), ...
    'Clinical fine-tuner source is outdated.');
assert(~isempty(strfind(fileread(codeFiles{1}),'source_patient_batch_plan_v1')), ...
    'The trainer lacks source/patient batch-plan support.');
assert(~isempty(strfind(fileread(codeFiles{1}),'clinical_fromscratch_trained_epochs_only_v1')), ...
    'This source folder contains an outdated trainer without fresh-training support.');
fprintf('Code source folder:\n%s\nDestination:\n%s\n',sourceDir,opts.destination);
if opts.codeOnly, fprintf('Copying code and batch indices; the waveform dataset will not be copied.\n'); end
quoted = cell(size(files));
hashes = cell(size(files));
for ii = 1:numel(files)
    assert(isempty(regexp(files{ii},'["$`\r\n]','once')), ...
        'Source path contains unsupported shell characters.');
    quoted{ii} = ['"' files{ii} '"'];
    if opts.verifyTransfers, hashes{ii} = file_sha256(files{ii}); end
    fprintf('  %s\n',files{ii});
end
parts = regexp(opts.destination,'^([^:]+):(.+)$','tokens','once');
assert(~isempty(parts),'Destination must have the form user@host:/absolute/directory/.');
host = parts{1}; remoteDir = regexprep(parts{2},'/+$','');
assert(~isempty(regexp(host,'^[A-Za-z0-9][A-Za-z0-9_.@-]*$','once')) && ...
    ~isempty(regexp(remoteDir,'^/[A-Za-z0-9_./ -]*$','once')), ...
    'Destination contains unsupported shell characters.');
status = system(sprintf('scp -C %s "%s"',strjoin(quoted,' '),opts.destination));
assert(status==0,'The code/plan batch copy did not complete successfully.');
if opts.verifyTransfers
    remotePaths = cell(size(files)); quotedRemote = cell(size(files));
    for ii = 1:numel(files)
        [~,name,ext] = fileparts(files{ii});
        assert(isempty(regexp([name ext],'[^A-Za-z0-9_. -]','once')), ...
            'A copied filename contains unsupported shell characters.');
        remotePaths{ii} = [remoteDir '/' name ext];
        quotedRemote{ii} = ['''' remotePaths{ii} ''''];
    end
    command = sprintf('ssh "%s" "sha256sum -- %s"',host,strjoin(quotedRemote,' '));
    [status,output] = system(command);
    assert(status==0,'Files were copied, but remote hash verification failed:\n%s',output);
    records = regexp(output,'(?m)^([0-9A-Fa-f]{64})[ *]+([^\r\n]+)','tokens');
    for ii = 1:numel(files)
        matches = find(cellfun(@(entry) strcmp(strtrim(entry{2}),remotePaths{ii}),records));
        assert(numel(matches)==1 && strcmpi(records{matches(1)}{1},hashes{ii}), ...
            'Remote file differs from the selected source: %s',remotePaths{ii});
    end
    fprintf('\nVERIFIED: all %d remote files match the source SHA-256 hashes.\n',numel(files));
else
    fprintf('\nFiles copied; remote checksum verification was disabled.\n');
end
fprintf('\nOn Squiggles: cd /data/MEG/Research/SpikeDetection/DL_model\n');
fprintf('Then run run_Step13c_ManojPlusClinical_FineTune_On_Squiggles.\n');
fprintf('For the 16/8/8 balanced experiment, run run_Step13g_ManojClinical_SourcePatientBalanced.\n');
fprintf('For fresh combined-data training, run run_Step13i_ManojClinical_FromScratch.\n');
fprintf('To bypass other MATLAB path copies: run(''/data/MEG/Research/SpikeDetection/DL_model/run_Step13i_ManojClinical_FromScratch.m'')\n');
end

function hash = file_sha256(path)
assert(usejava('jvm'),'Transfer verification requires MATLAB JVM support.');
md = java.security.MessageDigest.getInstance('SHA-256');
[fid,msg] = fopen(path,'rb');
assert(fid>=0,'Could not hash source file: %s',msg);
closeFile = onCleanup(@() fclose(fid)); %#ok<NASGU>
while ~feof(fid)
    bytes = fread(fid,4*1024*1024,'*uint8');
    if ~isempty(bytes), md.update(typecast(bytes,'int8')); end
end
digest = typecast(md.digest(),'uint8');
hash = lower(reshape(dec2hex(digest,2).',1,[]));
end
