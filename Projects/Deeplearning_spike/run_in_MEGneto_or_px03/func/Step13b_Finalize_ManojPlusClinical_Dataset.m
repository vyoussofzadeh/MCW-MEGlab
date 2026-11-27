function results = Step13b_Finalize_ManojPlusClinical_Dataset(optsIn)
% Finish an interrupted Step13b build without extracting raw MEG data again.
% Uses the saved .building.mat and a CSV exporter independent of writetable
% and istable, which can be affected by legacy FieldTrip compatibility paths.
% Default call on MEGneto:
%   results = Step13b_Finalize_ManojPlusClinical_Dataset;

if nargin<1 || isempty(optsIn), optsIn = struct(); end
if ispc, megRoot = 'Z:\'; else, megRoot = '/MEG_data'; end
opts.outFile = fullfile(megRoot,'AHW_SpikeAnalysis','Processed','ClinicalMarkedSpikes', ...
    'dataset_DL_ready_ManojPlusClinical_win_m250_p500_bp5_50.mat');
opts.verifyOriginalSplits = true;
fields = fieldnames(optsIn);
for ii = 1:numel(fields), opts.(fields{ii}) = optsIn.(fields{ii}); end
workingFile = [opts.outFile '.building.mat'];
assert(~isfile(opts.outFile),'Final dataset already exists; it will not be replaced:\n%s',opts.outFile);
assert(isfile(workingFile),'No saved build was found:\n%s',workingFile);

S = load(workingFile,'ExtractionAudit','ClinicalEpochs','ClinicalHoldout','buildInfo', ...
    'y_train','y_val','y_test','y_clinical_holdout','subject_id_train', ...
    'subject_id_val','subject_id_test','base_val','base_test');
required = {'ExtractionAudit','ClinicalEpochs','ClinicalHoldout','buildInfo', ...
    'y_train','y_val','y_test','y_clinical_holdout','subject_id_train', ...
    'subject_id_val','subject_id_test','base_val','base_test'};
assert(all(isfield(S,required)), ...
    'Saved build is incomplete. Leave it in place for inspection; do not rename it manually.');
assert(isa(S.ExtractionAudit,'table') && isa(S.ClinicalEpochs,'table') && ...
    isa(S.ClinicalHoldout,'table'),'Saved audit/provenance objects are not MATLAB tables.');
B = S.buildInfo;
assert(B.clinicalQCConfirmed && B.nClinicalTrain>0,'Build lacks confirmed clinical training epochs.');
assert(numel(S.y_train)==B.nOriginalTrain+B.nClinicalTrain, ...
    'Training-label count differs from the saved build information.');
assert(numel(S.subject_id_train)==numel(S.y_train) && ...
    all(ismember(S.y_train(:),[0 1])) && ...
    all(S.y_train(B.nOriginalTrain+1:end)==1), ...
    'Training identifiers or appended clinical positive labels are inconsistent.');
assert(numel(S.y_clinical_holdout)==B.nReservedClinicalPositives && ...
    all(S.y_clinical_holdout(:)==1),'Reserved clinical positive labels are incomplete.');
roles = string(S.ClinicalEpochs.clinical_split);
assert(all(ismember(roles,["train","reserved_positive_only"])) && ...
    sum(roles=="train")==B.nClinicalTrain && ...
    sum(roles=="reserved_positive_only")==B.nReservedClinicalPositives, ...
    'Saved provenance counts differ from build information.');

mBuild = matfile(workingFile);
for split = {'train','val','test','clinical_holdout'}
    suffix = split{1}; dimensions = size(mBuild,['X_' suffix]);
    assert(isequal(dimensions,[numel(S.(['y_' suffix])) 306 151]), ...
        'Saved %s array has unexpected dimensions.',suffix);
end

originalFile = remap_meg_path(B.originalManojDatasetFile,megRoot);
assert(isfile(originalFile),'Original Manoj dataset is needed for verification:\n%s',originalFile);
original = load(originalFile,'y_val','y_test','subject_id_val','subject_id_test','base_val','base_test');
for field = {'y_val','y_test','subject_id_val','subject_id_test','base_val','base_test'}
    name = field{1};
    assert(isequal(string(original.(name)(:)),string(S.(name)(:))), ...
        'Original evaluation metadata differ: %s',name);
end
if opts.verifyOriginalSplits
    fprintf('Verifying original validation/test arrays from the saved build...\n');
    mOriginal = matfile(originalFile);
    for split = {'val','test'}
        suffix = split{1}; n = numel(S.(['y_' suffix]));
        sourceSize = size(mOriginal,['X_' suffix]);
        buildSize = size(mBuild,['X_' suffix]);
        assert(isequal(sourceSize,buildSize),'Original %s array dimensions differ.',suffix);
        for first = 1:128:n
            last = min(first+127,n);
            if strcmp(suffix,'val')
                same = isequal(mOriginal.X_val(first:last,:,:),mBuild.X_val(first:last,:,:));
            else
                same = isequal(mOriginal.X_test(first:last,:,:),mBuild.X_test(first:last,:,:));
            end
            assert(same,'Original %s waveforms changed; the build was not finalized.',suffix);
        end
    end
    clear mOriginal
end

outDir = fileparts(opts.outFile);
auditFile = fullfile(outDir,'ManojPlusClinical_extraction_audit.csv');
provenanceFile = fullfile(outDir,'ManojPlusClinical_epoch_provenance.csv');
write_table_csv(S.ExtractionAudit,auditFile);
write_table_csv(S.ClinicalEpochs,provenanceFile);
finalizationInfo = struct('version','clinical_csv_recovery_v1', ...
    'completed',datestr(now),'originalEvaluationMetadataVerified',true, ...
    'originalValidationTestArraysVerified',logical(opts.verifyOriginalSplits), ...
    'auditFile',auditFile,'provenanceFile',provenanceFile);
save(workingFile,'finalizationInfo','-append');
clear mBuild
[ok,msg] = movefile(workingFile,opts.outFile);
assert(ok,'CSV exports completed, but dataset finalization failed: %s',msg);

results = struct('outFile',opts.outFile,'nOriginalTrain',B.nOriginalTrain, ...
    'nClinicalTrain',B.nClinicalTrain,'nReservedPositive',B.nReservedClinicalPositives, ...
    'nTrainSpike',sum(S.y_train==1),'nTrainRejected',sum(S.y_train==0), ...
    'auditFile',auditFile,'provenanceFile',provenanceFile, ...
    'originalValidationTestArraysVerified',logical(opts.verifyOriginalSplits));
fprintf('\nFinalized clinical training dataset:\n%s\n',opts.outFile);
fprintf('Training: %d spikes | %d rejected candidates.\n',results.nTrainSpike,results.nTrainRejected);
fprintf('Reserved clinical positives: %d (separate from original validation/test).\n',results.nReservedPositive);
end

function write_table_csv(T,csvFile)
% Quote every scalar field, including commas, quotes, and embedded newlines.
% Avoid both writetable and istable; leave the original MAT tables intact.
assert(isa(T,'table'),'CSV export requires a genuine MATLAB table.');
names = T.Properties.VariableNames;
columns = cell(1,numel(names));
for column = 1:numel(names), columns{column} = T.(names{column}); end
temporaryFile = [csvFile '.writing.csv'];
[fid,msg] = fopen(temporaryFile,'w','n','UTF-8');
assert(fid>=0,'Could not open CSV export: %s',msg);
closeFile = onCleanup(@() fclose(fid));
write_csv_row(fid,names);
for row = 1:size(T,1)
    values = cell(1,numel(names));
    for column = 1:numel(names)
        values{column} = columns{column}(row,:);
    end
    write_csv_row(fid,values);
end
[msg,number] = ferror(fid);
assert(number==0,'Could not write CSV export: %s',msg);
clear closeFile
[ok,msg] = movefile(temporaryFile,csvFile,'f');
assert(ok,'Could not finalize CSV export: %s',msg);
end

function write_csv_row(fid,values)
encoded = cell(size(values));
for ii = 1:numel(values)
    value = values{ii};
    while iscell(value) && numel(value)==1, value = value{1}; end
    if isempty(value)
        text = '';
    elseif ischar(value)
        assert(isrow(value),'CSV character fields must be a single row.');
        text = value;
    elseif islogical(value)
        assert(isscalar(value),'CSV logical fields must be scalar.');
        if value, text = 'true'; else, text = 'false'; end
    elseif isnumeric(value)
        assert(isscalar(value) && isreal(value),'CSV numeric fields must be real scalars.');
        if isinteger(value), text = char(string(value));
        else, text = sprintf('%.17g',double(value)); end
    elseif isa(value,'string') || isa(value,'categorical') || ...
            isa(value,'datetime') || isa(value,'duration')
        assert(isscalar(value),'CSV text/date fields must be scalar.');
        if ismissing(value), text = ''; else, text = char(string(value)); end
    else
        error('Unsupported CSV field class: %s',class(value));
    end
    encoded{ii} = ['"' strrep(text,'"','""') '"'];
end
fprintf(fid,'%s\n',strjoin(encoded,','));
end

function path = remap_meg_path(path,megRoot)
path = char(path);
if ~ispc && ~isempty(regexp(path,'^[Zz]:[\\/]','once'))
    path = fullfile(megRoot,strrep(path(4:end),'\','/'));
elseif ispc && strncmp(path,'/MEG_data/',10)
    path = fullfile(megRoot,strrep(path(11:end),'/','\'));
end
end
