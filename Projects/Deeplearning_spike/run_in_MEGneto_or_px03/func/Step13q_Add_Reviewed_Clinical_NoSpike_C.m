function R = Step13q_Add_Reviewed_Clinical_NoSpike_C(opts)
% Append clinical negatives to the original combined C MAT.
% Required opts: datasetFile, allClinicalMarksFile, outFile, plus either a
% reviewFile or the Step0e referenceNegativeFile from MR3 mark subtraction.
% Optional: dryRun=true, guardSec=0.15, parityOnly=false. Parity mode rebuilds
% saved clinical positives on the first candidate recording without writing.
% A run with different valid scales must reproduce its saved normalized
% clinical positives within the declared waveform tolerances.
% Completed recordings are checkpointed beside outFile and reused on retry.
% skipParityFailedRecordings (false) allows explicit, audited exclusions
% when rebuilt positive inputs exceed only the numerical parity limits.
% reviewFile CSV: ReviewID,PatientID,RawFile,CenterSec,ReviewFromSec,
% ReviewToSec,Source,ReviewLabel,Reviewer. Labels: no_spike/spike/unsure/blank.
% Set appendReviewedBackground=true to add reviewed ordinary background to
% a completed full or capped MR3 dataset while preserving its MR3 provenance.
% Human no_spike labels require a named reviewer. Reference-negative labels
% carry their own source and come from the saved subtraction.
% Known marks block candidate-window-plus-guard bounds. A reviewed spike
% blocks its full reviewed span plus guard.
% ClinicalEpochs, EventPlan, original train rows, and all val/test data remain
% untouched. New negatives and all review decisions have separate ledgers.

required={'datasetFile','allClinicalMarksFile','outFile'};
assert(isstruct(opts)&&isscalar(opts)&&all(isfield(opts,required)), ...
    'ClinicalNoSpike:Options','Supply datasetFile, allClinicalMarksFile and outFile.');
if ~isfield(opts,'dryRun'), opts.dryRun=true; end
if ~isfield(opts,'guardSec'), opts.guardSec=0.15; end
if ~isfield(opts,'parityOnly'), opts.parityOnly=false; end
if ~isfield(opts,'skipParityFailedRecordings'), opts.skipParityFailedRecordings=false; end
if ~isfield(opts,'reviewFile'), opts.reviewFile=''; end
if ~isfield(opts,'referenceNegativeFile'), opts.referenceNegativeFile=''; end
if ~isfield(opts,'appendReviewedBackground'), opts.appendReviewedBackground=false; end
assert(all(ismember(fieldnames(opts),[required {'dryRun','guardSec','reviewFile', ...
    'referenceNegativeFile','parityOnly','skipParityFailedRecordings','appendReviewedBackground'}])), ...
    'ClinicalNoSpike:Options','Unexpected option.');
referenceMode=strlength(string(opts.referenceNegativeFile))>0;
assert(xor(referenceMode,strlength(string(opts.reviewFile))>0), ...
    'ClinicalNoSpike:Options','Supply one reviewFile or referenceNegativeFile.');
appendBackground=opts.appendReviewedBackground;
validateattributes(appendBackground,{'logical','numeric'},{'scalar','binary'});
assert(~appendBackground||~referenceMode, 'ClinicalNoSpike:Options', ...
    'Appending background requires an approved reviewFile.');
inputFileField='reviewFile';
if referenceMode, inputFileField='referenceNegativeFile'; end
inputFields={'datasetFile',inputFileField,'allClinicalMarksFile'};
validateattributes(opts.guardSec,{'numeric'},{'scalar','real','finite','nonnegative'});
assert(isscalar(opts.dryRun)&&ismember(opts.dryRun,[0 1])&& ...
    isscalar(opts.parityOnly)&&ismember(opts.parityOnly,[0 1])&& ...
    isscalar(opts.skipParityFailedRecordings)&&ismember(opts.skipParityFailedRecordings,[0 1]), ...
    'ClinicalNoSpike:Options','dryRun, parityOnly and skipParityFailedRecordings must be true or false.');
for field=inputFields, opts.(field{1})=existing_file(opts.(field{1})); end
opts.outFile=char(opts.outFile);
[outDir,~,extension]=fileparts(opts.outFile);
assert(strcmpi(extension,'.mat'),'ClinicalNoSpike:Output','outFile must end in .mat.');
if isempty(outDir), outDir=pwd; opts.outFile=fullfile(outDir,opts.outFile); end
assert(~isfile(opts.outFile)&&~isfolder(opts.outFile), ...
    'ClinicalNoSpike:Exists','Output already exists; choose a new file.');
assert(~strcmp(path_key(opts.outFile),path_key(opts.datasetFile)), ...
    'ClinicalNoSpike:Output','Output must be separate from the source dataset.');
inputStamps=cellfun(@(field)file_stamp(opts.(field)),inputFields,'UniformOutput',false);
assert(H5F.is_hdf5(opts.datasetFile)>0,'ClinicalNoSpike:Dataset','Source must be a v7.3 MAT file.');
vars=whos('-file',opts.datasetFile); names={vars.name};
fields={'buildInfo','preprocessSpec','normalizationC','chanLabels','ClinicalEpochs', ...
    'CombinedSummary','training_source','y_train','y_val','y_test', ...
    'subject_id_train','subject_id_val','subject_id_test','base_train','event_uid_train', ...
    'FsModel','Cmodel','Tmodel'};
assert(all(ismember(fields,names)),'ClinicalNoSpike:Dataset','Missing combined-dataset metadata.');
fields=[fields intersect({'negative_source_train'},names,'stable')];
D=load(opts.datasetFile,fields{:});
assert(D.buildInfo.complete&&isfield(D.buildInfo,'clinicalAddition')&& ...
    ~isfield(D.buildInfo,'backgroundAddition')&&~isfield(D.buildInfo,'clinicalBackgroundAddition')&& ...
    ~ismember('ClinicalBackgroundEpochs',names)&& ...
    strcmp(D.normalizationC.version,'run_type_robust_v1')&& ...
    isequal([D.FsModel D.Cmodel D.Tmodel],[200 306 151])&& ...
    isequal(D.buildInfo.windowSec,[-0.25 0.5])&& ...
    isequal(D.preprocessSpec.bpFreq,[1 70])&& ...
    strcmp(D.preprocessSpec.lineNoiseMethod,'notch')&& ...
    isequal(D.preprocessSpec.notchBandHz,[59 61]), ...
    'ClinicalNoSpike:Dataset','Use a completed combined 1-70 Hz notch MAT without background additions.');
if appendBackground
    assert(isfield(D.buildInfo,'clinicalNoSpikeAddition')&&ismember('ClinicalNoSpikeEpochs',names), ...
        'ClinicalNoSpike:Dataset','Appending background requires the completed full or capped MR3 dataset.');
    priorMR3=kept_mr3_windows(opts.datasetFile,D);
    priorKeys=path_key(priorMR3.RawFile);
else
    assert(~isfield(D.buildInfo,'clinicalNoSpikeAddition')&&~ismember('ClinicalNoSpikeEpochs',names), ...
        'ClinicalNoSpike:Dataset','Use the original combined dataset or enable appendReviewedBackground.');
end
C=D.ClinicalEpochs;
clinicalFields={'raw_file','onset_local_seconds','subject','subject_key','run','Keep','ScaleMag','ScaleGrad'};
assert(istable(C)&&all(ismember(clinicalFields,C.Properties.VariableNames)), ...
    'ClinicalNoSpike:Clinical','Unexpected native ClinicalEpochs schema.');
assert(all(ismember(double(C.Keep),[0 1])),'ClinicalNoSpike:Clinical','Invalid clinical Keep flags.');
kept=C(logical(C.Keep),:);
assert(~isempty(kept),'ClinicalNoSpike:Clinical','No kept clinical positives in the source.');
clinicalKeys=path_key(C.raw_file); keptKeys=path_key(kept.raw_file);
assert(all(valid_text(keptKeys)),'ClinicalNoSpike:Clinical','A kept clinical recording has no raw path.');
clinicalOnsets=number_column(C.onset_local_seconds);
assert(all(isfinite(clinicalOnsets)&clinicalOnsets>=0), ...
    'ClinicalNoSpike:Clinical','Native clinical mark times are invalid.');
owners=subject_key(kept.subject_key);
assert(all(valid_text(owners))&&isequal(owners,subject_key(kept.subject)), ...
    'ClinicalNoSpike:Clinical','Clinical subject/subject_key identities disagree.');
trainIDs=subject_key(D.subject_id_train);
heldoutIDs=subject_key([D.subject_id_val(:);D.subject_id_test(:)]);
assert(all(ismember(owners,trainIDs))&&~any(ismember(owners,heldoutIDs)), ...
    'ClinicalNoSpike:Heldout','Clinical source recordings must belong only to original training subjects.');
for raw=unique(keptKeys).'
    take=keptKeys==raw;
    assert(numel(unique(owners(take)))==1&&numel(unique(string(kept.run(take))))==1, ...
        'ClinicalNoSpike:Ownership','A clinical raw recording has inconsistent patient/run ownership.');
end
nOriginal=numel(D.y_train);
src=matfile(opts.datasetFile);
valSize=size(src,'X_val'); testSize=size(src,'X_test');
assert(isequal(size(src,'X_train'),[nOriginal 306 151])&& ...
    isequal(valSize,[numel(D.y_val) 306 151])&&isequal(testSize,[numel(D.y_test) 306 151])&& ...
    all(ismember(double(D.y_train(:)),[0 1]))&& ...
    all([numel(D.subject_id_train) numel(D.base_train) numel(D.event_uid_train) numel(D.training_source)]==nOriginal), ...
    'ClinicalNoSpike:Alignment','Source epochs and training metadata are not aligned.');
assert(numel(unique(string(D.event_uid_train)))==nOriginal, ...
    'ClinicalNoSpike:UID','Original training event IDs are not unique.');
check_parallel_fields(vars,nOriginal);
clear src

A=readtable(opts.allClinicalMarksFile,'Delimiter',',','ReadVariableNames',true,'TextType','string');
assert(all(ismember({'raw_file','onset_local_seconds'},A.Properties.VariableNames)), ...
    'ClinicalNoSpike:Marks', ...
    'Expected raw_file and onset_local_seconds in %s. Read these columns: %s.', ...
    char(opts.allClinicalMarksFile),strjoin(A.Properties.VariableNames,', '));
markKeys=path_key(A.raw_file); markOnsets=number_column(A.onset_local_seconds);
assert(all(ismember(unique(keptKeys),markKeys)), ...
    'ClinicalNoSpike:Marks','The mark inventory does not cover every kept clinical training recording.');
relevant=ismember(markKeys,unique(keptKeys));
assert(all(isfinite(markOnsets(relevant))&markOnsets(relevant)>=0), ...
    'ClinicalNoSpike:Marks','Relevant all-clinical mark times must be finite recording-local seconds.');

negativeSource="clinical_reviewer_confirmed_no_spike";
uidPrefix="clinical_reviewed_nospike_";
labelDefinition='Explicit no_spike review with named reviewer';
referenceInfo=struct();
if referenceMode
    S=load(opts.referenceNegativeFile,'ReferenceNegatives','ReferenceInfo');
    assert(isfield(S,'ReferenceNegatives')&&istable(S.ReferenceNegatives)&& ...
        isfield(S,'ReferenceInfo')&&isstruct(S.ReferenceInfo)&&isscalar(S.ReferenceInfo)&& ...
        isfield(S.ReferenceInfo,'Version')&& ...
        strcmp(S.ReferenceInfo.Version,'clinical_mr3_reference_subtraction_v1'), ...
        'ClinicalNoSpike:Reference','Use the reference-negative MAT saved by Step0e.');
    Q=S.ReferenceNegatives;
    referenceInfo=S.ReferenceInfo;
    negativeSource="clinical_mr3_reference_unmatched";
    uidPrefix="clinical_mr3_reference_negative_";
    labelDefinition='MR3 candidate unmatched to an approved mark and clear of known marks in the model window plus guard';
else
    Q=readtable(opts.reviewFile,'TextType','string');
end
reviewFields={'ReviewID','PatientID','RawFile','CenterSec','ReviewFromSec','ReviewToSec','Source','ReviewLabel','Reviewer'};
assert(all(ismember(reviewFields,Q.Properties.VariableNames)), ...
    'ClinicalNoSpike:Review','The negative input is missing required columns.');
Q.ReviewID=clean_text(Q.ReviewID); Q.PatientID=subject_key(Q.PatientID);
Q.RawFile=clean_text(Q.RawFile); Q.Source=clean_text(Q.Source);
Q.Reviewer=clean_text(Q.Reviewer); Q.ReviewLabel=lower(clean_text(Q.ReviewLabel));
for field={'CenterSec','ReviewFromSec','ReviewToSec'}, Q.(field{1})=number_column(Q.(field{1})); end
assert(all(valid_text(Q.ReviewID))&&numel(unique(Q.ReviewID))==height(Q)&& ...
    all(valid_text(Q.PatientID))&&all(valid_text(Q.RawFile))&& ...
    all(ismember(Q.ReviewLabel,["no_spike","spike","unsure",""]))&& ...
    all(isfinite(Q.CenterSec)&Q.CenterSec>=0)&& ...
    all(isfinite(Q.ReviewFromSec)&Q.ReviewFromSec>=0)&& ...
    all(isfinite(Q.ReviewToSec)&Q.ReviewToSec>=Q.ReviewFromSec), ...
    'ClinicalNoSpike:Review','Invalid review IDs, patient/raw identities, labels or recording-local times.');
confirmed=Q.ReviewLabel=="no_spike"; reviewedSpike=Q.ReviewLabel=="spike";
reference=false(height(Q),1);
if referenceMode
    assert(ismember('ReferenceLabel',Q.Properties.VariableNames)&& ...
        all(number_column(Q.ReferenceLabel)==0)&&all(Q.Source==negativeSource)&& ...
        all(Q.ReviewLabel=="" & Q.Reviewer==""), ...
        'ClinicalNoSpike:Reference','Expected native subtraction label 0 and MR3 reference provenance.');
    reference(:)=true;
end
assert(all(valid_text(Q.Reviewer(confirmed)))&&all(valid_text(Q.Source(confirmed))), ...
    'ClinicalNoSpike:Reviewer','Every no_spike row requires a named Reviewer and Source.');
if appendBackground
    assert(all(Q.Source(confirmed)=="ordinary_background"),'ClinicalNoSpike:Review', ...
        'Use the approved ordinary-background windows from Step0g.');
end
noSpike=confirmed|reference;
Fs=200; rawKeys=path_key(Q.RawFile);
for raw=unique(rawKeys(noSpike|reviewedSpike)).'
    assert(numel(unique(Q.PatientID(rawKeys==raw & (noSpike|reviewedSpike))))==1, ...
        'ClinicalNoSpike:Ownership','A reviewed raw recording was assigned to different patients.');
end
sample=round(Q.CenterSec*Fs)+1;
key=rawKeys+"|"+string(sample);
assert(isempty(intersect(key(noSpike),key(reviewedSpike))), ...
    'ClinicalNoSpike:Contradiction','The same raw/sample has both spike and no_spike reviews. Resolve the contradiction.');
Audit=Q;
Audit.SampleDS=sample; Audit.OnsetSec=(sample-1)/Fs;
Audit.Subject=Q.PatientID; Audit.Base=repmat("",height(Q),1);
Audit.ModelFirstSec=Audit.OnsetSec-0.25; Audit.ModelLastSec=Audit.OnsetSec+0.50;
Audit.PlanEligible=false(height(Q),1); Audit.Keep=false(height(Q),1);
Audit.Reason=repmat("not_reviewed",height(Q),1);
Audit.Reason(Q.ReviewLabel=="unsure")="review_unsure";
Audit.Reason(reviewedSpike)="reviewed_spike_not_negative";
Audit.Reason(noSpike)="pending";
Audit.DuplicateOfReviewID=repmat("",height(Q),1);
Audit.DuplicateCount=ones(height(Q),1);
Audit.DuplicateReviewIDs=Q.ReviewID; Audit.Reviewers=Q.Reviewer;
Audit.KnownMarkCount=zeros(height(Q),1);
Audit.NearestKnownMarkSec=nan(height(Q),1);
Audit.output_array_row=nan(height(Q),1);
negativeRows=find(noSpike);
[~,first,group]=unique(key(noSpike));
for g=1:numel(first)
    members=negativeRows(group==g); chosen=negativeRows(first(g));
    Audit.DuplicateCount(chosen)=numel(members);
    Audit.DuplicateReviewIDs(chosen)=strjoin(Q.ReviewID(members),';');
    Audit.Reviewers(chosen)=strjoin(unique(Q.Reviewer(members),'stable'),';');
    duplicates=setdiff(members,chosen);
    Audit.Reason(duplicates)="duplicate_same_raw_sample";
    Audit.DuplicateOfReviewID(duplicates)=Q.ReviewID(chosen);
end
uniqueRows=sort(negativeRows(first));
for row=reshape(uniqueRows,1,[])
    hit=find(keptKeys==rawKeys(row));
    if isempty(hit), Audit.Reason(row)="not_a_kept_clinical_recording"; continue; end
    if Q.PatientID(row)~=owners(hit(1)), Audit.Reason(row)="patient_raw_mismatch"; continue; end
    if ismember(Q.PatientID(row),heldoutIDs), Audit.Reason(row)="heldout_patient"; continue; end
    Audit.RawFile(row)=string(kept.raw_file(hit(1)));
    Audit.Subject(row)=string(kept.subject(hit(1))); Audit.Base(row)=string(kept.run(hit(1)));
    reviewFirst=ceil(Q.ReviewFromSec(row)*Fs-8*eps(max(1,Q.ReviewFromSec(row)*Fs)))+1;
    reviewLast=floor(Q.ReviewToSec(row)*Fs+8*eps(max(1,Q.ReviewToSec(row)*Fs)))+1;
    if sample(row)-50<reviewFirst||sample(row)+100>reviewLast
        if referenceMode
            Audit.Reason(row)="model_window_outside_reference_span";
        else
            Audit.Reason(row)="full_model_window_not_reviewed";
        end
        continue;
    end
    known=[markOnsets(markKeys==rawKeys(row));clinicalOnsets(clinicalKeys==rawKeys(row))];
    Audit.KnownMarkCount(row)=numel(known);
    if ~isempty(known)
        [~,closest]=min(abs(known-Audit.OnsetSec(row)));
        Audit.NearestKnownMarkSec(row)=known(closest);
    end
    lo=Audit.ModelFirstSec(row); hi=Audit.ModelLastSec(row);
    slack=8*eps(max([1;abs(lo);abs(hi);abs(known)]));
    if any(known>=lo-opts.guardSec-slack & known<=hi+opts.guardSec+slack)
        Audit.Reason(row)="known_mark_in_window_plus_guard"; continue;
    end
    if appendBackground
        priorOnsets=priorMR3.OnsetSec(priorKeys==rawKeys(row));
        if any(lo<=priorOnsets+0.50+slack & hi>=priorOnsets-0.25-slack)
            Audit.Reason(row)="overlap_saved_mr3_epoch"; continue;
        end
    end
    spikes=find(reviewedSpike & rawKeys==rawKeys(row));
    if any(lo<=Q.ReviewToSec(spikes)+opts.guardSec+slack & ...
            hi>=Q.ReviewFromSec(spikes)-opts.guardSec-slack)
        Audit.Reason(row)="overlap_reviewed_spike_span_plus_guard"; continue;
    end
    if ~isfile(Audit.RawFile(row)), Audit.Reason(row)="raw_file_unavailable"; continue; end
    Audit.PlanEligible(row)=true; Audit.Reason(row)="planned";
end

% Header bounds are checked once per eligible recording, without reading signals.
planned=find(Audit.PlanEligible);
if ~isempty(planned), ensure_header_reader(); end
prep=clinical_options(D);
parityTolerance=struct('ScaleRelative',1e-6,'RelativeRMS',1e-4, ...
    'SampleAbsolute',1.1e-3,'SampleRelative',1e-4);
if opts.parityOnly
    assert(~isempty(planned),'ClinicalNoSpike:Empty','No eligible no-spike recordings for the parity check.');
    require_epoch_helpers();
    raw=Audit.RawFile(planned(1));
    fprintf('Parity recording: %s\nPrepare: %s\nFieldTrip: %s\n', ...
        char(raw),which('SpikeScout_Prepare_Run_C'),which('ft_preprocessing'));
    prepared=SpikeScout_Prepare_Run_C(char(raw),prep);
    [scale,scaleMatches]=check_prepared(prepared,D,kept,path_key(raw),parityTolerance);
    epochs=check_saved_positives(prepared,kept,D,opts.datasetFile,parityTolerance);
    R=struct('RawFile',raw,'Scales',scale,'ScaleMatches',all(scaleMatches), ...
        'PositiveEpochs',epochs,'Tolerance',parityTolerance,'Pass',all(epochs.Pass));
    disp(R.Scales);
    disp(R.PositiveEpochs);
    fprintf('Saved clinical parity passed: %d\n',R.Pass);
    return;
end
for raw=unique(Audit.RawFile(planned),'stable').'
    take=find(Audit.PlanEligible & Audit.RawFile==raw);
    h=ft_read_header(char(raw));
    assert(isfinite(h.Fs)&&h.Fs>140&&h.nSamples>0&&h.nTrials==1, ...
        'ClinicalNoSpike:Header','Expected a continuous native MEG recording with sufficient bandwidth.');
    duration=(double(h.nSamples)*double(h.nTrials)-1)/double(h.Fs);
    edge=double(prep.edgeGuardSec);
    for row=reshape(take,1,[])
        if Audit.ModelFirstSec(row)<0||Audit.ModelLastSec(row)>duration+1e-9
            Audit.PlanEligible(row)=false; Audit.Reason(row)="model_window_outside_recording";
        elseif Q.ReviewToSec(row)>duration+1e-9
            Audit.PlanEligible(row)=false; Audit.Reason(row)="review_span_outside_recording";
        elseif Audit.ModelFirstSec(row)<edge||Audit.ModelLastSec(row)>duration-edge
            Audit.PlanEligible(row)=false; Audit.Reason(row)="model_window_in_native_edge_guard";
        end
    end
end
B=Audit(uniqueRows,:);
B.EventUID=uidPrefix+B.ReviewID;
B.Label=zeros(height(B),1); B.ScaleMag=nan(height(B),1); B.ScaleGrad=nan(height(B),1);
assert(numel(unique(B.EventUID))==height(B)&&~any(ismember(B.EventUID,string(D.event_uid_train))), ...
    'ClinicalNoSpike:UID','New negative event IDs collide with existing training IDs.');
R=struct('outFile',opts.outFile,'dryRun',logical(opts.dryRun),'nOriginalTrain',nOriginal, ...
    'nConfirmedNoSpike',nnz(confirmed),'nReferenceNoSpike',nnz(reference),'nUniqueNoSpike',height(B), ...
    'nPlanned',nnz(B.PlanEligible),'nAdded',0,'Audit',Audit,'ClinicalNoSpikeEpochs',B);
fprintf('\nClinical negatives: %d reviewed, %d reference-subtracted, %d unique, %d eligible for native extraction.\n', ...
    nnz(confirmed),nnz(reference),height(B),nnz(B.PlanEligible));
fprintf('Original training: %d windows | spikes %d | no-spikes %d.\n', ...
    nOriginal,nnz(D.y_train==1),nnz(D.y_train==0));
if opts.dryRun
    fprintf('Dry run: no dataset or audit files were written. Inspect R.Audit and R.ClinicalNoSpikeEpochs.\n');
    return;
end
assert(any(B.PlanEligible),'ClinicalNoSpike:Empty','No eligible no-spike windows remain.');
require_epoch_helpers();
assert(usejava('jvm')==1,'ClinicalNoSpike:Java','Java is required for no-overwrite atomic publication.');
if ~isfolder(outDir), mkdir(outDir); end
checkpointDir=[opts.outFile '.parts'];
if ~isfolder(checkpointDir), mkdir(checkpointDir); end
lockPath=fullfile(checkpointDir,'.extraction.lock');
batchLock=lock_extraction(lockPath);
assert(~isfile(opts.outFile)&&~isfolder(opts.outFile), ...
    'ClinicalNoSpike:Exists','Output already exists: %s',opts.outFile);
helperNames={'SpikeScout_Prepare_Run_C','SpikeScout_Epochs_C','SpikeScout_NormalizationC', ...
    'SpikeScout_Notch60_C','ft_read_header','ft_preprocessing','ft_resampledata'};
helperPaths=cellfun(@which,helperNames,'UniformOutput',false);
helperStamps=cellfun(@file_stamp,helperPaths,'UniformOutput',false);
recipe=struct('Version','clinical_negative_part_v1','Inputs',{cellfun(@(f)opts.(f),inputFields, ...
    'UniformOutput',false)},'InputStamps',{inputStamps},'Preparation',prep, ...
    'ParityTolerance',parityTolerance,'MATLAB',version,'Helpers',{helperPaths}, ...
    'HelperStamps',{helperStamps},'ExtractorStamp',file_stamp([mfilename('fullpath') '.m']));
fprintf('Recording checkpoints: %s\n',checkpointDir);
working=[tempname(outDir) '.mat'];
cleanup=onCleanup(@() delete_if_exists(working)); %#ok<NASGU>
fprintf('Staging a copy of the original dataset...\n');
[ok,message]=copyfile(opts.datasetFile,working); assert(ok==1,'ClinicalNoSpike:Copy','%s',message);
buildInfo=D.buildInfo; buildInfo.complete=false; save(working,'buildInfo','-append');
dst=matfile(working,'Writable',true); nAdded=0;
rawFiles=unique(B.RawFile(B.PlanEligible),'stable');
ClinicalNoSpikeRunRecords=cell(numel(rawFiles),1);
checkpoints=cell(numel(rawFiles),1);
omittedWindows=zeros(numel(rawFiles),1);
failedPositives=zeros(numel(rawFiles),1);
patientIDs=strings(numel(rawFiles),1);
for run=1:numel(rawFiles)
    raw=rawFiles(run); runRows=find(B.PlanEligible & B.RawFile==raw);
    fprintf('Clinical negative extraction %d/%d | %d windows.\n',run,numel(rawFiles),numel(runRows));
    checkpoint=fullfile(checkpointDir,sprintf('run_%04d.mat',run));
    checkpoints{run}=checkpoint;
    events=B(runRows,{'EventUID','OnsetSec','SampleDS'});
    spec=struct('Recipe',recipe,'RawFile',char(raw),'RawStamp',file_stamp(char(raw)),'Events',events);
    [part,reused]=read_or_extract_part(checkpoint,spec,D,kept,opts.datasetFile, ...
        opts.skipParityFailedRecordings);
    if reused, fprintf('Reused completed recording checkpoint.\n'); end
    ClinicalNoSpikeRunRecords{run}=part.Record;
    if part.ExcludedByParity
        omittedWindows(run)=numel(runRows);
        failedPositives(run)=nnz(~part.Record.clinicalParity.PositiveEpochs.Pass);
        patientIDs(run)=B.PatientID(runRows(1));
        fprintf('Excluded %d new negatives after input parity check: %s\n', ...
            omittedWindows(run),char(raw));
    end
    B.Keep(runRows)=part.Keep;
    B.Reason(runRows)=part.Reason;
    B.ScaleMag(runRows)=part.Record.normalization.scaleMag;
    B.ScaleGrad(runRows)=part.Record.normalization.scaleGrad;
    accepted=runRows(part.Keep);
    for firstRow=1:32:numel(accepted)
        take=firstRow:min(firstRow+31,numel(accepted));
        dst.X_train(nOriginal+nAdded+take,1:306,1:151)=part.X(take,:,:);
    end
    dest=nOriginal+nAdded+(1:numel(accepted));
    B.output_array_row(accepted)=dest(:);
    nAdded=nAdded+numel(accepted);
    clear part
end
assert(nAdded>0,'ClinicalNoSpike:QC','No negative epoch survived native quality checks.');
assert(isequal(size(dst,'X_train'),[nOriginal+nAdded 306 151])&& ...
    isequal(size(dst,'X_val'),valSize)&&isequal(size(dst,'X_test'),testSize), ...
    'ClinicalNoSpike:Dimensions','Unexpected output array dimensions.');
clear dst
omitted=omittedWindows>0;
ClinicalNoSpikeParityExclusions=table(rawFiles(omitted),patientIDs(omitted), ...
    omittedWindows(omitted),failedPositives(omitted), ...
    'VariableNames',{'RawFile','PatientID','ExcludedWindows','FailedPositiveWindows'});
[found,index]=ismember(Audit.ReviewID,B.ReviewID);
Audit.Keep(found)=B.Keep(index(found)); Audit.Reason(found)=B.Reason(index(found));
Audit.output_array_row(found)=B.output_array_row(index(found));
added=sortrows(B(B.Keep,:),'output_array_row');
y_train=[double(D.y_train(:));zeros(nAdded,1)];
subject_id_train=[cellstr(string(D.subject_id_train(:)));cellstr(added.Subject)];
base_train=[cellstr(string(D.base_train(:)));cellstr(added.Base)];
event_uid_train=[string(D.event_uid_train(:));added.EventUID];
training_source=[string(D.training_source(:));repmat(negativeSource,nAdded,1)];
if isfield(D,'negative_source_train')
    assert(numel(D.negative_source_train)==nOriginal,'ClinicalNoSpike:Alignment','negative_source_train length mismatch.');
    negative_source_train=string(D.negative_source_train(:));
else
    negative_source_train=repmat("positive",nOriginal,1);
    negative_source_train(double(D.y_train(:))==0)="manoj_reviewer_rejected";
end
negative_source_train=[negative_source_train;repmat(negativeSource,nAdded,1)];
trainSubj=unique(subject_id_train,'stable');
CombinedSummary=D.CombinedSummary;
assert(istable(CombinedSummary)&&height(CombinedSummary)==1,'ClinicalNoSpike:Summary','Expected one-row CombinedSummary.');
if referenceMode
    CombinedSummary.NClinicalMR3ReferenceNoSpikeTrain=nAdded;
else
    CombinedSummary.NClinicalReviewedNoSpikeTrain=nAdded;
end
CombinedSummary.NTrain=numel(y_train); CombinedSummary.NTrainSpike=nnz(y_train==1);
CombinedSummary.NTrainNoSpike=nnz(y_train==0);
buildInfo.complete=true;
buildVersion='reviewed_clinical_nospike_C_v1';
if referenceMode, buildVersion='mr3_reference_clinical_nospike_C_v1'; end
addition=struct('Version',buildVersion, ...
    'sourceDataset',opts.datasetFile,'reviewFile',opts.reviewFile, ...
    'allClinicalMarksFile',opts.allClinicalMarksFile,'inputStamps',{inputStamps}, ...
    'guardSec',opts.guardSec,'windowSec',[-0.25 0.5],'nConfirmedRows',nnz(confirmed), ...
    'nReferenceRows',nnz(reference),'referenceNegativeFile',opts.referenceNegativeFile, ...
    'referenceInfo',referenceInfo,'negativeSource',negativeSource, ...
    'nPlanned',nnz(B.PlanEligible),'nAdded',nAdded,'created',datestr(now,30), ...
    'labelDefinition',labelDefinition,'parityTolerance',parityTolerance, ...
    'skipParityFailedRecordings',logical(opts.skipParityFailedRecordings), ...
    'nParityExcludedRecordings',nnz(omitted),'nParityExcludedWindows',sum(omittedWindows), ...
    'knownMarkRule','Candidate full window plus guard contains no known recording-local mark', ...
    'reviewedSpikeRule','Candidate window cannot overlap a reviewed spike span plus guard', ...
    'helperPaths',{{which('SpikeScout_Prepare_Run_C'),which('SpikeScout_Epochs_C')}}, ...
    'originalProvenance','Original ClinicalEpochs, EventPlan, RunRecords and Tsummary remain unchanged');
if appendBackground
    addition.Version='reviewed_clinical_background_C_v1';
    buildInfo.clinicalBackgroundAddition=addition;
    provenance=struct('ClinicalBackgroundEpochs',B,'ClinicalBackgroundReviewAudit',Audit, ...
        'ClinicalBackgroundRunRecords',{ClinicalNoSpikeRunRecords}, ...
        'ClinicalBackgroundParityExclusions',ClinicalNoSpikeParityExclusions);
else
    buildInfo.clinicalNoSpikeAddition=addition;
    provenance=struct('ClinicalNoSpikeEpochs',B,'ClinicalNoSpikeReviewAudit',Audit, ...
        'ClinicalNoSpikeRunRecords',{ClinicalNoSpikeRunRecords}, ...
        'ClinicalNoSpikeParityExclusions',ClinicalNoSpikeParityExclusions);
end
save(working,'-struct','provenance','-append');
save(working,'y_train','subject_id_train','base_train','event_uid_train','training_source', ...
    'negative_source_train','trainSubj','CombinedSummary','buildInfo','-append');
for k=1:3
    assert(isequal(file_stamp(opts.(inputFields{k})),inputStamps{k}), ...
        'ClinicalNoSpike:InputChanged','An input changed during extraction. No dataset was published.');
end
assert(~isfile(opts.outFile)&&~isfolder(opts.outFile),'ClinicalNoSpike:Exists','Output appeared during extraction.');
source=java.io.File(working); target=java.io.File(opts.outFile);
javaMethod('move','java.nio.file.Files',source.toPath(),target.toPath(),javaArray('java.nio.file.CopyOption',0));
R.nAdded=nAdded; R.Audit=Audit; R.R.ParityExcludedRecordings=ClinicalNoSpikeParityExclusions;
if any(omitted), disp(R.ParityExcludedRecordings); end
disp(CombinedSummary);
fprintf('Saved %d clinical negative epochs to a new dataset:\n%s\n',nAdded,opts.outFile);
try
    for k=1:numel(checkpoints), delete_if_exists(checkpoints{k}); end
    clear batchLock
    delete_if_exists(lockPath);
    rmdir(checkpointDir);
catch ME
    warning('ClinicalNoSpike:CheckpointCleanup','The dataset was saved. Checkpoint cleanup: %s',ME.message);
end
end

function E=kept_mr3_windows(datasetFile,D)
S=load(datasetFile,'ClinicalNoSpikeEpochs');
E=S.ClinicalNoSpikeEpochs;
fields={'Keep','RawFile','OnsetSec','EventUID','output_array_row'};
assert(istable(E)&&all(ismember(fields,E.Properties.VariableNames))&&all(ismember(E.Keep,[0 1])), ...
    'ClinicalNoSpike:MR3','The existing MR3 table is missing required provenance.');
E=sortrows(E(logical(E.Keep),:),'output_array_row');
source=string(D.training_source(:));
rows=find(source=="clinical_mr3_reference_unmatched");
uid=string(D.event_uid_train(:));
assert(~isempty(rows)&&isequal(double(E.output_array_row),rows)&& ...
    isequal(string(E.EventUID),uid(rows))&& ...
    all(D.y_train(rows)==0)&&all(valid_text(path_key(E.RawFile)))&& ...
    all(isfinite(E.OnsetSec)&E.OnsetSec>=0), 'ClinicalNoSpike:MR3', ...
    'The existing MR3 provenance does not align with the saved training rows.');
end

function [part,reused]=read_or_extract_part(checkpoint,spec,D,clinical,datasetFile,skipParityFailed)
reused=false;
if isfile(checkpoint)
    saved=load(checkpoint,'part','spec');
    if isfield(saved,'part')&&isfield(saved,'spec')&&same_checkpoint_spec(saved.spec,spec)
        part=saved.part;
        if ~isfield(part,'ExcludedByParity'), part.ExcludedByParity=false; end
        check_part(part,height(spec.Events));
        if part.ExcludedByParity
            parity=part.Record.clinicalParity;
            check_parity_failure(spec.RawFile,parity.Scales,parity.PositiveEpochs,skipParityFailed);
        end
        part.Record.checkpoint=struct('Reused',true, ...
            'ExtractorStamp',saved.spec.Recipe.ExtractorStamp);
        reused=true;
        return;
    end
end
prepared=SpikeScout_Prepare_Run_C(spec.RawFile,spec.Recipe.Preparation);
tolerance=spec.Recipe.ParityTolerance;
[scale,scaleMatches]=check_prepared(prepared,D,clinical,path_key(spec.RawFile),tolerance);
verified=table();
excludedByParity=false;
if ~all(scaleMatches)
    verified=check_saved_positives(prepared,clinical,D,datasetFile,tolerance);
    excludedByParity=~all(verified.Pass);
    if excludedByParity
        check_parity_failure(spec.RawFile,scale,verified,skipParityFailed);
    else
        fprintf(['Original normalized inputs matched for all %d saved positives | ' ...
            'max relative RMS %.3g | max sample tolerance ratio %.3g.\n'], ...
            height(verified),max(verified.RelativeRMS),max(verified.MaxSampleToleranceRatio));
    end
end
record=rmfield(prepared,{'data','goodSamples'});
record.clinicalParity=struct('Scales',scale,'ScaleMatches',all(scaleMatches), ...
    'PositiveEpochs',verified,'Tolerance',tolerance);
record.checkpoint=struct('Reused',false,'ExtractorStamp',spec.Recipe.ExtractorStamp);
events=spec.Events;
n=height(events);
part=struct('Keep',false(n,1),'Reason',strings(n,1),'Record',record, ...
    'ExcludedByParity',excludedByParity);
if excludedByParity
    part.Reason(:)="excluded_parity_limits";
    part.X=zeros(0,306,151,'single');
else
    X=zeros(n,306,151,'single');
    written=0;
    for first=1:32:n
        take=(first:min(first+31,n)).';
        [epochs,E]=SpikeScout_Epochs_C(prepared,events.OnsetSec(take),[-0.25 0.5]);
        assert(isequal(double(E.SampleDS(:)),double(events.SampleDS(take)))&& ...
            numel(E.Keep)==numel(take),'ClinicalNoSpike:Clock','Native extraction used a different sample grid.');
        part.Keep(take)=logical(E.Keep);
        part.Reason(take)=string(E.Reason);
        count=nnz(E.Keep);
        assert(isa(epochs,'single')&&isequal(size(epochs),[count 306 151]), ...
            'ClinicalNoSpike:Epochs','Native helper returned invalid normalized epoch dimensions.');
        if count>0, X(written+(1:count),:,:)=epochs; end
        written=written+count;
    end
    part.X=X(1:written,:,:);
end
clear prepared
check_part(part,n);
assert(isequal(file_stamp(spec.RawFile),spec.RawStamp), ...
    'ClinicalNoSpike:InputChanged','The recording changed during extraction: %s',spec.RawFile);
stage=[tempname(fileparts(checkpoint)) '.mat'];
cleanup=onCleanup(@()delete_if_exists(stage)); %#ok<NASGU>
save(stage,'part','spec','-v7.3');
[ok,message]=movefile(stage,checkpoint,'f');
assert(ok==1,'ClinicalNoSpike:Checkpoint','Could not publish recording checkpoint: %s',message);
end

function equal=same_checkpoint_spec(saved,spec)
% The same v1 extraction and numerical limits are used. Record the driver
% stamp for provenance, while permitting a logging or failure-policy edit.
equal=false;
if ~isstruct(saved)||~isscalar(saved)||~isfield(saved,'Recipe')|| ...
        ~isstruct(saved.Recipe)||~isscalar(saved.Recipe)||~isfield(saved.Recipe,'ExtractorStamp')
    return;
end
saved.Recipe=rmfield(saved.Recipe,'ExtractorStamp');
spec.Recipe=rmfield(spec.Recipe,'ExtractorStamp');
equal=isequaln(saved,spec);
end

function check_parity_failure(raw,scale,report,skipParityFailed)
disp(scale);
disp(report(~report.Pass,:));
allRebuilt=all(report.Rebuilt & isfinite(report.RelativeRMS) & ...
    isfinite(report.MaxAbsDifference) & isfinite(report.MaxSampleToleranceRatio));
if ~skipParityFailed || ~allRebuilt
    error('ClinicalNoSpike:Parity','Saved positive inputs failed parity for %s.',raw);
end
end

function check_part(part,n)
assert(islogical(part.Keep)&&isequal(size(part.Keep),[n 1])&& ...
    isequal(size(part.Reason),[n 1])&&isa(part.X,'single')&& ...
    isequal(size(part.X),[nnz(part.Keep) 306 151])&&all(isfinite(part.X(:))), ...
    'ClinicalNoSpike:Checkpoint','A recording checkpoint has inconsistent windows or QC rows.');
parity=part.Record.clinicalParity;
if parity.ScaleMatches
    failed=false;
else
    report=parity.PositiveEpochs;
    assert(~isempty(report)&&all(report.Rebuilt & isfinite(report.RelativeRMS) & ...
        isfinite(report.MaxSampleToleranceRatio)), ...
        'ClinicalNoSpike:Checkpoint','A recording checkpoint has invalid positive-window comparisons.');
    failed=any(~report.Pass);
end
assert(failed==part.ExcludedByParity && (~failed||~any(part.Keep)), ...
    'ClinicalNoSpike:Checkpoint','Checkpoint parity status and extracted windows disagree.');
end

function cleanup=lock_extraction(path)
handle=java.io.RandomAccessFile(path,'rw');
try
    channel=handle.getChannel();
    lock=channel.tryLock();
    assert(~isempty(lock),'ClinicalNoSpike:InProgress','Another MATLAB session is using this output.');
catch ME
    handle.close();
    rethrow(ME);
end
cleanup=onCleanup(@()release_extraction(handle,lock));
end

function release_extraction(handle,lock)
handleCleanup=onCleanup(@()handle.close()); %#ok<NASGU>
lock.release();
end

function prep=clinical_options(D)
% Match Step13b's clinical-positive preprocessing; original Manoj run QC is separate.
prep=D.preprocessSpec; prep.channelLabels=D.chanLabels;
prep.badChannels=strings(0,1); prep.excludedIntervalsSec=zeros(0,2);
assert(isfield(prep,'edgeGuardSec')&&isscalar(prep.edgeGuardSec)&&isfinite(prep.edgeGuardSec)&&prep.edgeGuardSec>=0, ...
    'ClinicalNoSpike:Preprocessing','Source preprocessing has no valid native edge guard.');
end

function require_epoch_helpers()
assert(exist('SpikeScout_Prepare_Run_C','file')==2&&exist('SpikeScout_Epochs_C','file')==2, ...
    'ClinicalNoSpike:Helpers','Add the native Normalization C preparation and epoch helpers.');
end

function [scale,match]=check_prepared(R,D,C,rawKey,tolerance)
assert(isequal(channel_key(R.channelLabels),channel_key(D.chanLabels))&&R.Fs==200&& ...
    isequal(R.options.bpFreq,[1 70])&&R.options.bpOrder==D.preprocessSpec.bpOrder&& ...
    strcmp(R.options.lineNoiseMethod,'notch')&&R.options.lineFrequency==D.preprocessSpec.lineFrequency&& ...
    isequal(R.options.notchBandHz,[59 61])&&R.options.notchDesignOrder==D.preprocessSpec.notchDesignOrder, ...
    'ClinicalNoSpike:Preprocessing','Native preprocessing or channel order differs from original clinical positives.');
take=path_key(C.raw_file)==rawKey;
assert(any(take),'ClinicalNoSpike:Scale','No native clinical scale record matches this recording.');
oldMag=double(C.ScaleMag(take)); oldGrad=double(C.ScaleGrad(take));
assert(all(isfinite(oldMag)&oldMag>0)&all(isfinite(oldGrad)&oldGrad>0), ...
    'ClinicalNoSpike:Scale','Native clinical scale provenance is invalid.');
newMag=R.normalization.scaleMag;
newGrad=R.normalization.scaleGrad;
validateattributes(newMag,{'numeric'},{'scalar','finite','positive'});
validateattributes(newGrad,{'numeric'},{'scalar','finite','positive'});
relative=[max(abs(oldMag-newMag)./oldMag); max(abs(oldGrad-newGrad)./oldGrad)];
match=relative<=tolerance.ScaleRelative;
scale=table(["mag";"grad"],[oldMag(1);oldGrad(1)],[newMag;newGrad],relative, ...
    'VariableNames',{'SensorType','SavedScale','RecomputedScale','MaxRelativeDifference'});
end

function report=check_saved_positives(R,C,D,datasetFile,tolerance)
assert(all(ismember({'output_array_row','event_uid'},C.Properties.VariableNames)), ...
    'ClinicalNoSpike:Parity','ClinicalEpochs needs saved training row indices and event IDs.');
take=find(path_key(C.raw_file)==path_key(R.rawFile));
onsets=number_column(C.onset_local_seconds(take));
rows=number_column(C.output_array_row(take));
src=matfile(datasetFile);
dims=size(src,'X_train');
assert(~isempty(rows)&&numel(unique(rows))==numel(rows)&& ...
    all(isfinite(rows) & rows==fix(rows) & rows>=1 & rows<=dims(1)), ...
    'ClinicalNoSpike:Parity','ClinicalEpochs has invalid saved training row indices.');
savedUID=string(D.event_uid_train(:));
trainPatients=subject_key(D.subject_id_train);
assert(all(D.y_train(rows)==1)&&isequal(savedUID(rows),string(C.event_uid(take)))&& ...
    isequal(trainPatients(rows),subject_key(C.subject_key(take))), ...
    'ClinicalNoSpike:Parity','Saved training rows do not match the clinical positives.');
rebuilt=false(numel(rows),1);
relative=nan(numel(rows),1);
absolute=nan(numel(rows),1);
sampleRatio=nan(numel(rows),1);
for first=1:32:numel(rows)
    block=first:min(first+31,numel(rows));
    [X,audit]=SpikeScout_Epochs_C(R,onsets(block),[-0.25 0.50]);
    assert(numel(audit.Keep)==numel(block) && ...
        isequal(size(X),[nnz(audit.Keep) 306 151]), ...
        'ClinicalNoSpike:Parity','Rebuilt epoch dimensions do not match the saved inputs.');
    rebuilt(block)=logical(audit.Keep);
    savedIndices=block(audit.Keep);
    for k=1:numel(savedIndices)
        j=savedIndices(k);
        saved=double(src.X_train(rows(j),1:306,1:151));
        [relative(j),absolute(j),sampleRatio(j)]=epoch_difference(saved,double(X(k,:,:)),tolerance);
    end
end
pass=rebuilt & isfinite(relative) & isfinite(sampleRatio) & ...
    relative<=tolerance.RelativeRMS & sampleRatio<=1;
report=table(rows,onsets,rebuilt,relative,absolute,sampleRatio,pass,savedUID(rows), ...
    'VariableNames',{'TrainingRow','OnsetSec','Rebuilt','RelativeRMS','MaxAbsDifference', ...
    'MaxSampleToleranceRatio','Pass','EventUID'});
end

function [relative,absolute,sampleRatio]=epoch_difference(saved,rebuilt,tolerance)
if ~any(saved(:)) || any(~isfinite(saved(:))) || any(~isfinite(rebuilt(:)))
    relative=NaN;
    absolute=NaN;
    sampleRatio=NaN;
    return;
end
delta=rebuilt(:)-saved(:);
relative=norm(delta)/norm(saved(:));
absolute=max(abs(delta));
allowed=tolerance.SampleAbsolute+tolerance.SampleRelative*abs(saved(:));
sampleRatio=max(abs(delta)./allowed);
end

function check_parallel_fields(vars,n)
known={'X_train','y_train','subject_id_train','base_train','event_uid_train','negative_source_train'};
for k=1:numel(vars)
    v=vars(k);
    aligned=~isempty(v.size)&&(v.size(1)==n || ...
        (numel(v.size)==2&&any(v.size==1)&&prod(v.size)==n));
    if endsWith(v.name,'_train')&&~ismember(v.name,known)&&aligned
        error('ClinicalNoSpike:ParallelMetadata','Unhandled epoch-aligned training metadata %s; refusing to leave it misaligned.',v.name);
    end
end
end

function ensure_header_reader()
if exist('ft_read_header','file')~=2
    root='/MEG_data/MEG_Tools/fieldtrip/fieldtrip_2022';
    if isfolder(root), addpath(root); ft_defaults; end
end
assert(exist('ft_read_header','file')==2,'ClinicalNoSpike:FieldTrip','Initialize FieldTrip before checking native recording bounds.');
end

function value=number_column(value)
if isnumeric(value), value=double(value(:)); else, value=str2double(string(value(:))); end
end

function value=clean_text(value)
numericMissing=false;
if isnumeric(value), numericMissing=~isfinite(double(value(:))); end
value=string(value);
value=strtrim(value(:));
value(ismissing(value)|numericMissing)="";
end

function flag=valid_text(value)
flag=~ismissing(value)&strlength(strtrim(value))>0;
end

function key=subject_key(value)
key=lower(clean_text(value)); key=regexprep(key,'\s+','');
key=regexprep(key,'_run_?[0-9]+.*$',''); key=regexprep(key,'[^a-z0-9]','');
end

function key=path_key(value)
key=replace(clean_text(value),'\','/');
windows=~cellfun(@isempty,regexp(cellstr(key),'^(?:[A-Za-z]:/|//)','once'));
key(windows)=lower(key(windows));
end

function key=channel_key(value)
key=regexprep(upper(clean_text(value)),'\s+','');
end

function path=existing_file(value)
assert(ischar(value)||(isstring(value)&&isscalar(value)),'ClinicalNoSpike:Path','Paths must be text scalars.');
path=char(value); assert(isfile(path),'ClinicalNoSpike:MissingFile','Missing input: %s',path);
[ok,entry]=fileattrib(path); assert(ok&&isscalar(entry),'ClinicalNoSpike:Path','Could not resolve input path.');
path=entry.Name;
end

function stamp=file_stamp(path)
entry=dir(path); assert(isscalar(entry)&&~entry.isdir,'ClinicalNoSpike:Path','Expected one file.');
stamp=[entry.bytes entry.datenum];
end

function delete_if_exists(path)
if isfile(path), delete(path); end
end
