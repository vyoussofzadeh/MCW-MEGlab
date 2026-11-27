function samplingInfo = Step13g_Validate_SourcePatient_BatchPlan(planFile,y,sources,subjects,datasetFile,nEpochs,batchSize)
% Independently check every batch before any model weights are updated.
% Indices refer ONLY to X_train, with the complete row metadata matched.
assert(isfile(planFile),'Missing source/patient batch plan:\n%s',planFile);
P = load(planFile);
required = {'BatchRows','PlanYTrain','PlanSourceTrain','PlanSubjectTrain', ...
    'planVersion','datasetName','planSeed','groupBatchCounts','groupRowRepeatCaps'};
assert(all(isfield(P,required)),'Batch plan is incomplete or uses an unsupported format.');
assert(strcmp(char(P.planVersion),'source_patient_batch_plan_v1'),'Unsupported batch-plan version.');
[~,name,ext] = fileparts(datasetFile);
assert(strcmp(char(P.datasetName),[name ext]),'Batch plan names a different dataset.');
y = double(y(:)); sources = string(sources(:)); subjects = string(subjects(:));
patientKeys = regexprep(lower(subjects),'[^a-z0-9]','');
assert(isequal(double(P.PlanYTrain(:)),y) && ...
    isequal(string(P.PlanSourceTrain(:)),sources) && ...
    isequal(string(P.PlanSubjectTrain(:)),subjects), ...
    'Batch-plan training row order/labels/sources/patients differ from this dataset.');
assert(numel(sources)==numel(y) && numel(subjects)==numel(y) && ...
    all(ismember(y,[0 1])) && all(strlength(patientKeys)>0), ...
    'Training source or patient metadata are invalid.');
code = zeros(numel(y),1);
code(sources=="manoj_reviewer" & y==0) = 1;
code(sources=="manoj_reviewer" & y==1) = 2;
code(sources=="clinical_report_positive" & y==1) = 3;
assert(all(code>0),'Unsupported source/label combination in training data.');
quota = [16;8;8];
available = [sum(code==1);sum(code==2);sum(code==3)];
assert(all(available>0),'All three training source groups must be present.');
nBatches = max(ceil(available./quota));
drawsPerEpoch = nBatches*quota;
repeatCaps = ceil(drawsPerEpoch./available);
assert(batchSize==32 && isequal(double(P.groupBatchCounts(:)),quota), ...
    'This experiment requires exact 16/8/8 batches of 32.');
assert(isequal(double(P.groupRowRepeatCaps(:)),repeatCaps),'Unexpected per-epoch repetition limits.');
assert(isnumeric(P.BatchRows) && isreal(P.BatchRows) && ...
    size(P.BatchRows,1)==32 && size(P.BatchRows,2)==nBatches && ...
    size(P.BatchRows,3)>=nEpochs,'Batch-plan dimensions do not match this run.');
usedRows = double(P.BatchRows(:,:,1:nEpochs));
assert(all(isfinite(usedRows(:))) && all(usedRows(:)==floor(usedRows(:))) && ...
    all(usedRows(:)>=1 & usedRows(:)<=numel(y)),'Batch plan contains invalid training indices.');
uniqueCoverage = zeros(nEpochs,3);
maxRowRepeats = zeros(nEpochs,3);
maxPatientShare = zeros(nEpochs,3);
patientCounts = zeros(3,1);
for epoch = 1:nEpochs
    oneEpoch = usedRows(:,:,epoch);
    for batch = 1:nBatches
        oneBatch = code(oneEpoch(:,batch));
        assert(isequal([sum(oneBatch==1);sum(oneBatch==2);sum(oneBatch==3)],quota), ...
            'Wrong source counts in epoch %d batch %d.',epoch,batch);
    end
    rowCounts = accumarray(oneEpoch(:),1,[numel(y) 1]);
    for group = 1:3
        mask = code==group;
        assert(sum(rowCounts(mask))==drawsPerEpoch(group) && ...
            max(rowCounts(mask))<=repeatCaps(group), ...
            'Source draw/repetition limit failed in epoch %d group %d.',epoch,group);
        [~,~,patientCode] = unique(patientKeys(mask));
        nPatients = max(patientCode);
        patientCounts(group) = nPatients;
        availableByPatient = accumarray(patientCode,1,[nPatients 1]);
        drawnByPatient = accumarray(patientCode,rowCounts(mask),[nPatients 1]);
        capacities = repeatCaps(group)*availableByPatient;
        assert(all(drawnByPatient<=capacities),'Patient capacity exceeded.');
        unsaturated = drawnByPatient<capacities;
        if sum(unsaturated)>1
            assert(max(drawnByPatient(unsaturated))-min(drawnByPatient(unsaturated))<=1, ...
                'Patient quotas are not balanced among unsaturated patients.');
        end
        if any(unsaturated)
            assert(all(drawnByPatient(~unsaturated)<=min(drawnByPatient(unsaturated))+1), ...
                'A capped patient was allocated more draws than the max-min level.');
        end
        uniqueCoverage(epoch,group) = sum(rowCounts(mask)>0);
        maxRowRepeats(epoch,group) = max(rowCounts(mask));
        maxPatientShare(epoch,group) = max(drawnByPatient)/drawsPerEpoch(group);
    end
end
samplingInfo = struct('mode','source_patient_batch_plan_v1','planFile',planFile, ...
    'planSeed',double(P.planSeed),'groupNames',{{'Manoj rejected','Manoj spikes','Clinical spikes'}}, ...
    'groupBatchCounts',quota,'groupAvailable',available,'groupEpochCounts',drawsPerEpoch, ...
    'groupRowRepeatCaps',repeatCaps,'groupPatientCounts',patientCounts, ...
    'nBatches',nBatches,'nEpochsValidated',nEpochs,'uniqueCoverage',uniqueCoverage, ...
    'maxRowRepeats',maxRowRepeats,'maxPatientShare',maxPatientShare, ...
    'batchRows',P.BatchRows(:,:,1:nEpochs));
if isfield(P,'metadataSha256'), samplingInfo.rowMetadataSHA256 = char(P.metadataSha256); end
fprintf('\nVerified source/patient plan: %d batches per epoch, each [16 rejected / 8 Manoj / 8 clinical].\n',nBatches);
fprintf('Per-epoch row repetition caps: rejected %d | Manoj spike %d | clinical spike %d.\n',repeatCaps);
fprintf('Only X_train rows are used; validation/test/reserved clinical data are excluded.\n');
end
