function varargout = process_ft_sourceanalysis_conn_wPLI_2026(varargin)
% LCMV source reconstruction, debiased wPLI, and eigenvector centrality.
%
% Save as process_ft_sourceanalysis_conn_wPLI_2026_2.m in the Brainstorm user
% process folder. Requires Brainstorm and its FieldTrip plugin.
% Inputs: imported, artifact-cleaned epochs with one channel file and the
% same sampling rate and sample count. Epoch start times may differ.
% Analysis time is zero-based within each epoch; original bounds are saved.
% Surface and volume grids supported; mixed grids rejected.
%
% All frequencies: one source time-frequency file [source x 1 x frequency].
% Average: one source time-frequency file containing a single band, with
% centrality of frequency-averaged connectivity, NOT average centrality.
% Original connectivity can be exported to a companion MAT.
% Centrality implementation: original eigenvector_centrality_und (default),
% or updated ComputeCentrality. Original retains signed weights and legacy
% NaN handling; the negative-weight option applies only to Updated.
% This selection does not revert other preprocessing or display choices.
%
% The previously unused fconn checkbox now controls full-resolution
% COMPUTATION and defaults to false. Display interpolation is a separate
% option; otherwise unsampled sources are NaN. Exact sampled values and
% source indices are always saved in Options.
%
% Based on the process by Vahab YoussofZadeh, 2022.
% This function is part of the Brainstorm software:
% https://neuroimage.usc.edu/brainstorm
% Copyright (c) University of Southern California & McGill University.
% This software is distributed under the terms of the GNU General Public
% License as published by the Free Software Foundation. Further details on
% the GPLv3 license can be found at http://www.gnu.org/copyleft/gpl.html.
% FOR RESEARCH PURPOSES ONLY. THE SOFTWARE IS PROVIDED "AS IS," AND THE
% UNIVERSITY OF SOUTHERN CALIFORNIA AND ITS COLLABORATORS DO NOT MAKE ANY
% WARRANTY, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO WARRANTIES OF
% MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE, NOR DO THEY ASSUME
% ANY LIABILITY OR RESPONSIBILITY FOR THE USE OF THIS SOFTWARE.
% For more information type "brainstorm license" at command prompt.

eval(macro_method);
end

%% ===== DESCRIPTION =====
function sProcess = GetDescription() %#ok<DEFNU>
sProcess.Comment = 'FieldTrip: source wPLI / eigenvector centrality - 2026';
sProcess.Category = 'Custom';
sProcess.SubGroup = 'Connectivity';
sProcess.Index = 690;
sProcess.Description = 'https://github.com/vyoussofzadeh/MCW-MEGlab/tree/master/BS_additions/BS_Conn';
sProcess.InputTypes = {'data'};
sProcess.OutputTypes = {'timefreq'};
sProcess.nInputs = 1;
sProcess.nMinFiles = 1;

sProcess.options.sensortype.Comment = 'Sensor type:';
sProcess.options.sensortype.Type = 'combobox_label';
sProcess.options.sensortype.Value = {'MEG', ...
    {'MEG', 'MEG GRAD', 'MEG MAG', 'EEG', 'SEEG', 'ECOG'; ...
     'MEG', 'MEG GRAD', 'MEG MAG', 'EEG', 'SEEG', 'ECOG'}};
sProcess.options.headmodelindex.Comment = 'Head model index (0 = active/default):';
sProcess.options.headmodelindex.Type = 'value';
sProcess.options.headmodelindex.Value = {0, '', 0};
sProcess.options.orientation.Comment = 'Source orientation:';
sProcess.options.orientation.Type = 'combobox_label';
sProcess.options.orientation.Value = {'normal', ...
    {'Brainstorm cortical normal (surface only)', 'LCMV maximum-power orientation'; ...
     'normal', 'maxpower'}};
sProcess.options.Lfoi.Comment = 'Lower frequency:';
sProcess.options.Lfoi.Type = 'value';
sProcess.options.Lfoi.Value = {1, 'Hz', 2};
sProcess.options.Ufoi.Comment = 'Upper frequency:';
sProcess.options.Ufoi.Type = 'value';
sProcess.options.Ufoi.Value = {55, 'Hz', 2};
sProcess.options.freqstep.Comment = 'Frequency sampling step (0 = all FFT bins):';
sProcess.options.freqstep.Type = 'value';
sProcess.options.freqstep.Value = {1, 'Hz', 2};
sProcess.options.dsample.Comment = 'Resample data (0 = keep original rate):';
sProcess.options.dsample.Type = 'value';
sProcess.options.dsample.Value = {500, 'Hz', 0};
sProcess.options.conn.Comment = 'Number of sources for connectivity:';
sProcess.options.conn.Type = 'value';
sProcess.options.conn.Value = {1500, '', 0};
sProcess.options.fconn.Comment = 'Compute ALL sources (high memory/time cost)';
sProcess.options.fconn.Type = 'checkbox';
sProcess.options.fconn.Value = 0;
sProcess.options.fillmap.Comment = 'Fill unsampled display points using nearest source';
sProcess.options.fillmap.Type = 'checkbox';
sProcess.options.fillmap.Value = 0;
sProcess.options.saveMode.Comment = 'Save centrality as:';
sProcess.options.saveMode.Type = 'combobox';
sProcess.options.saveMode.Value = {1, ...
    {'All frequencies (one time-frequency file)', ...
     'Centrality of average connectivity (one frequency band)'}};
sProcess.options.centralityimpl.Comment = 'Centrality implementation:';
sProcess.options.centralityimpl.Type = 'combobox_label';
sProcess.options.centralityimpl.Value = {'original', ...
    {'Original eigenvector_centrality_und (legacy handling)', ...
     'Updated ComputeCentrality (explicit solver)'; ...
     'original', 'updated'}};
sProcess.options.negative.Comment = 'Negative weights (Updated implementation only):';
sProcess.options.negative.Type = 'combobox_label';
sProcess.options.negative.Value = {'keep', ...
    {'Keep signed weights (original behavior)', 'Set negative weights to zero'; ...
     'keep', 'zero'}};
sProcess.options.saveconnect.Comment = 'Also export original connectivity to a companion MAT file';
sProcess.options.saveconnect.Type = 'checkbox';
sProcess.options.saveconnect.Value = 0;
end

function Comment = FormatComment(sProcess) %#ok<DEFNU>
Comment = sProcess.Comment;
end

%% ===== RUN =====
function OutputFiles = Run(sProcess, sInputs) %#ok<DEFNU>
OutputFiles = {};
bst_progress('start', 'Source wPLI', 'Validating inputs...');
progressCleanup = onCleanup(@() bst_progress('stop')); 
try
    OutputFiles = RunAnalysis(sProcess, sInputs);
catch ME
    bst_report('Error', sProcess, sInputs, ...
        getReport(ME, 'extended', 'hyperlinks', 'off'));
end
end

function OutputFiles = RunAnalysis(sProcess, sInputs)
OutputFiles = {};
if isempty(sInputs)
    error('wPLI:Input', 'Select at least one imported data file.');
end
[isInstalled, errMsg] = bst_plugin('Install', 'fieldtrip');
if ~isInstalled
    error('wPLI:FieldTrip', '%s', errMsg);
end
ft_defaults;

Modality       = ReadOption(sProcess, 'sensortype', 'MEG');
HeadModelIndex = ReadOption(sProcess, 'headmodelindex', 0);
Orientation    = ReadOption(sProcess, 'orientation', 'normal');
Lfoi           = ReadOption(sProcess, 'Lfoi', 1);
Ufoi           = ReadOption(sProcess, 'Ufoi', 55);
FrequencyStep  = ReadOption(sProcess, 'freqstep', 1);
ResampleRate   = ReadOption(sProcess, 'dsample', 500);
Connres        = ReadOption(sProcess, 'conn', 1500);
FullResolution = logical(ReadOption(sProcess, 'fconn', 0));
FillMap        = logical(ReadOption(sProcess, 'fillmap', 0));
SaveMode       = ReadOption(sProcess, 'saveMode', 1);
CentralityImpl = ReadOption(sProcess, 'centralityimpl', 'original');
NegativePolicy = ReadOption(sProcess, 'negative', 'keep');
SaveConnect    = logical(ReadOption(sProcess, 'saveconnect', 0));
validateattributes(HeadModelIndex, {'numeric'}, {'scalar','integer','nonnegative','finite'});
validateattributes(Connres, {'numeric'}, {'scalar','integer','>=',2,'finite'});
validateattributes(Lfoi, {'numeric'}, {'scalar','positive','finite'});
validateattributes(Ufoi, {'numeric'}, {'scalar','>=',Lfoi,'finite'});
validateattributes(ResampleRate, {'numeric'}, {'scalar','nonnegative','finite'});
validateattributes(FrequencyStep, {'numeric'}, {'scalar','nonnegative','finite'});
if ~ismember(SaveMode, [1,2]) || ...
        ~ismember(Orientation, {'normal','maxpower'}) || ...
        ~ismember(CentralityImpl, {'original','updated'}) || ...
        ~ismember(NegativePolicy, {'keep','zero'})
    error('wPLI:Options', 'Invalid save mode, orientation, centrality implementation, or negative-weight policy.');
end
CentralitySettings = GetCentralitySettings(CentralityImpl,NegativePolicy);
bst_report('Info',sProcess,sInputs, ...
    ['Centrality implementation: ' CentralitySettings.Function '. ' CentralitySettings.NonfinitePolicy]);
if strcmp(CentralityImpl,'original') && ~strcmp(NegativePolicy,'keep')
    bst_report('Info',sProcess,sInputs, ...
        'Original centrality retains signed weights; the Updated-only negative-weight option is ignored.');
end

%% Channels and head model
if numel(unique({sInputs.ChannelFile})) ~= 1
    error('wPLI:Channels', 'All input files must use the same channel file.');
end
ChannelMat = in_bst_channel(sInputs(1).ChannelFile);
nChannels = numel(ChannelMat.Channel);
iChannels = channel_find(ChannelMat.Channel, Modality);
if isempty(iChannels)
    error('wPLI:Channels', 'No channels match sensor type %s.', Modality);
end
isChannelGood = true(nChannels,1);
for iInput = 1:numel(sInputs)
    flags = in_bst_data(sInputs(iInput).FileName, 'ChannelFlag');
    if numel(flags.ChannelFlag) ~= nChannels
        error('wPLI:Channels', 'Channel count mismatch in input %d.', iInput);
    end
    isChannelGood = isChannelGood & (flags.ChannelFlag(:) == 1);
end
iChannelsData = iChannels(isChannelGood(iChannels));
iChannelsData = iChannelsData(:)';
if numel(iChannelsData) < 2
    error('wPLI:Channels', 'At least two good selected channels are required.');
end
CombinedChannelFlag = ones(nChannels,1);
CombinedChannelFlag(~isChannelGood) = -1;

sStudyChan = bst_get('ChannelFile', sInputs(1).ChannelFile);
if isempty(sStudyChan) || isempty(sStudyChan.HeadModel)
    error('wPLI:HeadModel', 'No head model is available for this channel file.');
end
if HeadModelIndex == 0
    HeadModelIndex = sStudyChan.iHeadModel;
end
if isempty(HeadModelIndex) || HeadModelIndex < 1 || ...
        HeadModelIndex > numel(sStudyChan.HeadModel)
    error('wPLI:HeadModel', 'Choose an existing head model index or set a default head model.');
end
HeadModelFile = sStudyChan.HeadModel(HeadModelIndex).FileName;
HeadModelMat = in_bst_headmodel(HeadModelFile);
HeadModelType = lower(HeadModelMat.HeadModelType);
if ~ismember(HeadModelType, {'surface','volume'})
    error('wPLI:HeadModel', 'This version supports surface and volume grids, not mixed grids.');
end
nSources = size(HeadModelMat.GridLoc,1);
if nSources < 3 || size(HeadModelMat.GridLoc,2) ~= 3 || ...
        any(~isfinite(HeadModelMat.GridLoc(:))) || ...
        size(HeadModelMat.Gain,1) ~= nChannels || ...
        size(HeadModelMat.Gain,2) ~= 3*nSources
    error('wPLI:HeadModel', 'Expected GridLoc [N x 3] and Gain [channels x 3N], with N >= 3.');
end

% Brainstorm converter, without automatically adding reference sensors.
% Remove the other modality's cached model from this LOCAL copy so combined
% MEG/EEG head models cannot select the wrong volume conductor.
ConversionModel = HeadModelMat;
if strncmpi(Modality, 'MEG', 3)
    otherField = 'ftHeadmodelEeg';
else
    otherField = 'ftHeadmodelMeg';
end
if isfield(ConversionModel, otherField)
    ConversionModel = rmfield(ConversionModel, otherField);
end
[ftHeadmodel, ftLeadfield, iChannelsData] = ...
    out_fieldtrip_headmodel(ConversionModel, ChannelMat, iChannelsData, 0);
clear ConversionModel;
if numel(ftLeadfield.leadfield) ~= nSources
    error('wPLI:HeadModel', 'Converted leadfield does not match the source grid.');
end

% Anatomical normals apply only to a surface grid. Maximum-power orientation
% uses the XYZ leadfields and is chosen when computing the COMMON filter.
if strcmpi(Orientation, 'normal')
    if ~strcmpi(HeadModelType, 'surface') || ...
            ~isfield(HeadModelMat, 'GridOrient') || ...
            ~isequal(size(HeadModelMat.GridOrient), [nSources,3])
        error('wPLI:Orientation', 'Cortical-normal orientation requires a surface model with GridOrient [N x 3].');
    end
    for iSource = 1:nSources
        normal = HeadModelMat.GridOrient(iSource,:)';
        normalNorm = norm(normal);
        if ~isfinite(normalNorm) || normalNorm <= 0
            error('wPLI:Orientation', 'Invalid normal at source %d.', iSource);
        end
        ftLeadfield.leadfield{iSource} = ...
            ftLeadfield.leadfield{iSource} * (normal / normalNorm);
    end
end
if FullResolution
    idx = (1:nSources)';
else
    idx = unique(round(linspace(1, nSources, min(Connres,nSources))))';
end
nNodes = numel(idx);
ftLeadfieldNew = ftLeadfield;
ftLeadfieldNew.pos = ftLeadfield.pos(idx,:);
ftLeadfieldNew.inside = true(nNodes,1);
ftLeadfieldNew.leadfield = ftLeadfield.leadfield(idx);
for k = 1:nNodes
    L = ftLeadfieldNew.leadfield{k};
    if isempty(L) || any(~isfinite(L(:))) || norm(L,'fro') == 0
        error('wPLI:Leadfield', 'Invalid/zero leadfield at original source %d.', idx(k));
    end
end

%% Imported epochs: raw FieldTrip structure, not a mixture with .avg
bst_progress('text', 'Loading epochs...');
ftData = out_fieldtrip_data(sInputs(1).FileName, ChannelMat, iChannelsData, 0);
ftData.trial = cell(1,numel(sInputs));
ftData.time = cell(1,numel(sInputs));
TimeReference = [];
InputTimeBounds = zeros(numel(sInputs),2);
InputSampleCount = zeros(1,numel(sInputs));
InputSamplingRate = zeros(1,numel(sInputs));
InputNAvg = zeros(1,numel(sInputs));
for iInput = 1:numel(sInputs)
    DataMat = in_bst_data(sInputs(iInput).FileName);
    if ~isnumeric(DataMat.F) || size(DataMat.F,1) ~= nChannels
        error('wPLI:Data', 'Input %d must be an imported numeric data matrix.', iInput);
    end
    t = double(DataMat.Time(:)');
    [analysisTime,TimeReference,timeInfo] = ValidateEpochTime( ...
        t,size(DataMat.F,2),TimeReference,iInput);
    InputTimeBounds(iInput,:) = timeInfo.OriginalBounds;
    InputSampleCount(iInput) = timeInfo.SampleCount;
    InputSamplingRate(iInput) = timeInfo.SamplingRate;
    trial = double(DataMat.F(iChannelsData,:));
    if any(~isfinite(trial(:)))
        error('wPLI:Data', 'Input %d contains nonfinite selected data samples.', iInput);
    end
    ftData.trial{iInput} = trial;
    % Only the time origin is standardized; no samples are moved or removed.
    ftData.time{iInput} = analysisTime;
    if isfield(DataMat,'nAvg') && ~isempty(DataMat.nAvg)
        InputNAvg(iInput) = DataMat.nAvg;
    else
        InputNAvg(iInput) = 1;
    end
end
ftData.fsample = 1/TimeReference.dt;
bst_report('Info',sProcess,sInputs,sprintf( ...
    ['Epoch time axes normalized to seconds from each epoch start; ' ...
     '%d samples at %.12g Hz. Original bounds are saved in Options.InputTimeBounds.'], ...
    TimeReference.nSamples,ftData.fsample));
OriginalRate = ftData.fsample;
if ResampleRate > 0
    if Ufoi >= min(OriginalRate,ResampleRate)/2
        error('wPLI:Frequency', 'Upper frequency must be below original and output Nyquist frequencies.');
    end
    if abs(ResampleRate-OriginalRate) > OriginalRate*1e-8
        cfg = [];
        cfg.resamplefs = ResampleRate;
        cfg.detrend = 'no';
        ftData = ft_resampledata(cfg, ftData);
    end
elseif Ufoi >= OriginalRate/2
    error('wPLI:Frequency', 'Upper frequency must be below the original Nyquist frequency.');
end
if ~isequal(ftData.label(:), ftLeadfieldNew.label(:))
    error('wPLI:Channels', 'Data and leadfield channel labels/order differ.');
end

%% One common scalar spatial filter per source
bst_progress('text', 'Computing common LCMV filters...');
cfg = [];
cfg.covariance = 'yes';
cfg.covariancewindow = 'all';
cfg.preproc.demean = 'yes';
covData = ft_timelockanalysis(cfg, ftData);
cfg = [];
cfg.method = 'lcmv';
cfg.sourcemodel = ftLeadfieldNew;
cfg.headmodel = ftHeadmodel;
cfg.lcmv.lambda = '10%';
cfg.lcmv.keepfilter = 'yes';
cfg.lcmv.projectmom = 'no';
cfg.lcmv.fixedori = 'no';
if strcmpi(Orientation,'maxpower')
    cfg.lcmv.fixedori = 'yes';
end
sourceWhole = ft_sourceanalysis(cfg, covData);
if ~isfield(sourceWhole,'avg') || ~isfield(sourceWhole.avg,'filter') || ...
        numel(sourceWhole.avg.filter) ~= nNodes
    error('wPLI:Filter', 'FieldTrip did not return one filter per requested source.');
end
if isfield(sourceWhole.avg,'label')
    filterLabels = sourceWhole.avg.label;
elseif isfield(sourceWhole,'label')
    filterLabels = sourceWhole.label;
else
    filterLabels = covData.label;
end
[present, channelOrder] = ismember(filterLabels(:), ftData.label(:));
if ~all(present) || numel(unique(channelOrder)) ~= numel(channelOrder)
    error('wPLI:Filter', 'Could not align filter channels to input channels.');
end
W = zeros(nNodes,numel(channelOrder));
for k = 1:nNodes
    w = sourceWhole.avg.filter{k};
    if ~isequal(size(w),[1,numel(channelOrder)]) || any(~isfinite(w))
        error('wPLI:Filter', 'Source %d did not produce a finite scalar filter.', idx(k));
    end
    W(k,:) = w;
end
% Direct application keeps the common orientation identical across trials.
vs = struct();
vs.label = arrayfun(@(x)sprintf('source_%d',x),idx,'UniformOutput',false);
vs.fsample = ftData.fsample;
vs.time = ftData.time;
vs.trial = cell(size(ftData.trial));
for iInput = 1:numel(ftData.trial)
    vs.trial{iInput} = W * ftData.trial{iInput}(channelOrder,:);
end

%% Fourier spectra
bst_progress('text', 'Computing source Fourier spectra...');
epochSamples = cellfun(@(x)size(x,2),vs.trial);
cfg = [];
cfg.output = 'fourier';
cfg.method = 'mtmfft';
cfg.taper = 'dpss';
cfg.tapsmofrq = 2;
cfg.foilim = [Lfoi,Ufoi];
cfg.keeptrials = 'yes';
cfg.pad = max(4,ceil(max(epochSamples)/vs.fsample));
freq = ft_freqanalysis(cfg,vs);
FourierConfig = cfg;
if isempty(freq.freq) || ~strcmp(freq.dimord,'rpttap_chan_freq')
    error('wPLI:Fourier', 'Expected Fourier data with dimensions rpttap_chan_freq.');
end
if ~isequal(freq.label(:),vs.label(:))
    error('wPLI:Fourier', 'Fourier source labels/order changed.');
end
if size(freq.fourierspctrm,1) < 2
    error('wPLI:Fourier', 'Debiased wPLI needs at least two trial/taper observations.');
end
fIndices = SelectFrequencyBins(freq.freq,FrequencyStep);
fSelected = freq.freq(fIndices);
nFreq = numel(fSelected);

%% Compute one connectivity matrix at a time
if SaveMode == 1
    Centrality = zeros(nNodes,nFreq);
else
    Centrality = [];
    SumConnectivity = zeros(nNodes,nNodes);
    CountConnectivity = zeros(nNodes,nNodes);
end
RawConnectivity = [];
if SaveConnect
    RawConnectivity = zeros(nNodes,nNodes,nFreq,'single');
end
NegativeCount = zeros(1,nFreq);
InvalidCount = zeros(1,nFreq);
offDiagonal = ~eye(nNodes);
cfgConn = [];
cfgConn.method = 'wpli_debiased';
for iFreq = 1:nFreq
    bst_progress('text',sprintf('wPLI: %g Hz (%d/%d)...',fSelected(iFreq),iFreq,nFreq));
    cfgSel = [];
    cfgSel.frequency = [fSelected(iFreq),fSelected(iFreq)];
    freqOne = ft_selectdata(cfgSel,freq);
    conn = ft_connectivityanalysis(cfgConn,freqOne);
    if ~isequal(conn.label(:),vs.label(:))
        error('wPLI:Connectivity', 'Connectivity source order changed.');
    end
    A = reshape(conn.wpli_debiasedspctrm,nNodes,nNodes);
    if SaveConnect
        RawConnectivity(:,:,iFreq) = single(A);
    end
    NegativeCount(iFreq) = nnz(A(offDiagonal) < 0);
    InvalidCount(iFreq) = nnz(~isfinite(A(offDiagonal)));
    if SaveMode == 1
        Centrality(:,iFreq) = ComputeSelectedCentrality(A,CentralityImpl,NegativePolicy);
    else
        [SumConnectivity,CountConnectivity] = AccumulateConnectivity( ...
            SumConnectivity,CountConnectivity,A,CentralityImpl);
    end
end
if SaveMode == 2
    A = SumConnectivity ./ CountConnectivity;
    A(CountConnectivity == 0) = NaN;
    Centrality = ComputeSelectedCentrality(A,CentralityImpl,NegativePolicy);
end
if any(InvalidCount)
    bst_report('Warning',sProcess,sInputs, ...
        ['Some off-diagonal connectivity estimates were nonfinite. ' ...
         CentralitySettings.NonfinitePolicy ' Counts are saved in Options.']);
end
if strcmpi(CentralitySettings.NegativeWeightPolicy,'keep') && any(NegativeCount)
    bst_report('Warning',sProcess,sInputs, ...
        ['Signed weights were retained. Absolute eigenvector scores on signed graphs ' ...
         'are not standard nonnegative-network centrality.']);
end

%% Map sampled sources back to the original grid
DisplayToNode = zeros(nSources,1);
DisplayToNode(idx) = (1:nNodes)';
if FillMap && nNodes < nSources
    DisplayToNode = NearestSourceMap(ftLeadfield.pos,idx);
end
CentralityFull = nan(nSources,size(Centrality,2));
displayRows = find(DisplayToNode > 0);
CentralityFull(displayRows,:) = Centrality(DisplayToNode(displayRows),:);

%% Provenance shared by display output and optional connectivity export
Options = struct();
Options.ScriptVersion = '2026-09-18-centrality-option';
Options.ConnectivityMethod = 'wpli_debiased';
Options.FieldTripParameter = 'wpli_debiasedspctrm';
Options.GraphMeasure = 'eigenvector_centrality';
Options.CentralityImplementation = CentralityImpl;
Options.CentralityFunction = CentralitySettings.Function;
Options.CentralitySolver = CentralitySettings.Solver;
Options.CentralityNormalization = CentralitySettings.Normalization;
Options.NegativeWeightPolicyRequested = NegativePolicy;
Options.NegativeWeightPolicy = CentralitySettings.NegativeWeightPolicy;
Options.NonfinitePolicy = CentralitySettings.NonfinitePolicy;
Options.DiagonalPolicy = CentralitySettings.DiagonalPolicy;
Options.SymmetryPolicy = CentralitySettings.SymmetryPolicy;
Options.Frequencies = fSelected;
Options.FourierBinIndices = fIndices;
Options.RequestedFrequencyLimits = [Lfoi,Ufoi];
Options.RequestedFrequencyStep = FrequencyStep;
Options.FourierConfig = FourierConfig;
Options.OriginalSamplingRate = OriginalRate;
Options.OutputSamplingRate = vs.fsample;
Options.EpochTimeBounds = [vs.time{1}(1),vs.time{1}(end)];
Options.TimeAxisPolicy = 'zero-based seconds within each epoch; signal samples unchanged before optional resampling';
Options.InputTimeBounds = InputTimeBounds;
Options.InputSampleCount = InputSampleCount;
Options.InputSamplingRate = InputSamplingRate;
Options.TimeOriginOffsets = InputTimeBounds(:,1);
Options.TimeGridTolerance = TimeReference.tolerance;
Options.CovarianceWindow = 'all';
Options.Regularization = '10%';
Options.SensorType = Modality;
Options.GoodChannels = iChannelsData;
Options.ChannelLabels = ftData.label;
Options.CombinedChannelFlag = CombinedChannelFlag;
Options.ChannelFile = sInputs(1).ChannelFile;
Options.SourceOrientation = Orientation;
Options.HeadModelIndex = HeadModelIndex;
Options.HeadModelFile = HeadModelFile;
Options.SelectedSourceIndices = idx;
Options.SelectedSourcePositions = ftLeadfield.pos(idx,:);
Options.SelectedSourceLabels = vs.label;
Options.PositionUnit = ftLeadfield.unit;
Options.RequestedSourceCount = Connres;
Options.FullResolutionComputation = FullResolution;
Options.FillDisplayMap = FillMap;
Options.DisplayToNode = DisplayToNode;
Options.CentralityAtSelectedSources = Centrality;
Options.NegativeEdgeCounts = NegativeCount;
Options.NonfiniteEdgeCounts = InvalidCount;
Options.InputFiles = {sInputs.FileName};
Options.InputNAvg = InputNAvg;
Options.nInputTrials = numel(sInputs);
Options.nFourierObservations = size(freq.fourierspctrm,1);
Options.Cumtapcnt = freq.cumtapcnt;
Options.MatlabVersion = version;
Options.FieldTripVersion = ft_version;
Options.SaveMode = SaveMode;
Options.ConnectivityExportFile = '';
if SaveMode == 1
    Options.Aggregation = 'one centrality map per frequency';
else
    Options.Aggregation = 'mean raw connectivity across selected frequencies, then centrality';
end
if strcmpi(Orientation,'normal')
    directions = HeadModelMat.GridOrient(idx,:);
    Options.SourceDirections = bsxfun(@rdivide,directions,sqrt(sum(directions.^2,2)));
elseif isfield(sourceWhole.avg,'ori')
    Options.SourceDirections = sourceWhole.avg.ori;
end

%% Output location
if numel(sInputs) == 1
    iStudyOut = sInputs(1).iStudy;
    sStudyOut = bst_get('Study',iStudyOut);
    RefDataFile = sInputs(1).FileName;
else
    [sStudyOut,iStudyOut] = bst_process('GetOutputStudy',sProcess,sInputs);
    RefDataFile = [];
end
if isempty(iStudyOut) || isempty(sStudyOut)
    error('wPLI:Output', 'Could not determine the output study.');
end
OutputDir = bst_fileparts(file_fullpath(sStudyOut.FileName));

%% Optional original matrices: companion export, not a database item
if SaveConnect
    ExportDir = fullfile(OutputDir,'wpli_exports');
    if ~exist(ExportDir,'dir')
        [ok,msg] = mkdir(ExportDir);
        if ~ok, error('wPLI:Output','%s',msg); end
    end
    ExportFile = file_unique(fullfile(ExportDir,'wpli_connectivity.mat'));
    Options.ConnectivityExportFile = file_short(ExportFile);
    Export = struct();
    Export.Connectivity = RawConnectivity;
    Export.Dimord = 'source_source_frequency';
    Export.Frequencies = fSelected;
    Export.SourceIndices = idx;
    Export.SourcePositions = ftLeadfield.pos(idx,:);
    Export.SourceLabels = vs.label;
    Export.HeadModelFile = HeadModelFile;
    Export.Options = Options;
    % v7.3 supports large arrays; exported matrices retain NaNs/negatives.
    save(ExportFile,'-struct','Export','-v7.3');
    bst_report('Info',sProcess,sInputs,['Connectivity export: ' ExportFile]);
end

%% Save a single registered Brainstorm file
bst_progress('text','Saving centrality and processing metadata...');
FileMat = db_template('timefreqmat');
FileMat.TF = reshape(CentralityFull,nSources,1,size(CentralityFull,2));
% Brainstorm spectra use interval bounds for a singleton time dimension.
FileMat.Time = Options.EpochTimeBounds;
FileMat.RowNames = 1:nSources;
FileMat.DataType = 'results';
FileMat.Measure = 'none';
FileMat.Method = 'wpli_eigenvector';
if SaveMode == 1
    FileMat.Freqs = fSelected(:)';
    FileMat.Comment = sprintf('wPLI-debiased: eigenvector centrality | %g-%g Hz | %s', ...
        fSelected(1),fSelected(end),Orientation);
    FileTag = 'timefreq_wpli_eigenvector';
else
    % Band metadata only: averaging was already performed on connectivity.
    FileMat.Freqs = {sprintf('%g-%g Hz',fSelected(1),fSelected(end)), ...
        sprintf('%.15g, %.15g',fSelected(1),fSelected(end)), 'mean'};
    FileMat.Comment = sprintf('wPLI-debiased: centrality of mean connectivity | %g-%g Hz | %s', ...
        fSelected(1),fSelected(end),Orientation);
    FileTag = 'timefreq_wpli_eigenvector_avg';
end
FileMat.Comment = [FileMat.Comment ' | EC: ' CentralityImpl];
FileMat.DataFile = RefDataFile;
FileMat.HeadModelFile = HeadModelFile;
FileMat.HeadModelType = HeadModelType;
FileMat.SurfaceFile = HeadModelMat.SurfaceFile;
FileMat.DisplayUnits = 'a.u.';
FileMat.nAvg = 1;
FileMat.Leff = 1;
FileMat.Options = Options;
if strcmpi(HeadModelType,'volume')
    FileMat.GridLoc = HeadModelMat.GridLoc;
else
    FileMat.GridLoc = [];
end
% This scalar map has no mixed/three-component Grid2Source atlas mapping.
FileMat.GridAtlas = [];
FileMat = bst_history('add',FileMat,'compute',sprintf( ...
    'LCMV (%s; lambda 10%%), wpli_debiased, eigenvector centrality; %d trials; %d sources.', ...
    Orientation,numel(sInputs),nNodes));
FileMat = bst_history('add',FileMat,'compute',Options.Aggregation);
FileMat = bst_history('add',FileMat,'compute',sprintf( ...
    'Centrality: %s; negative weights: %s. %s', ...
    Options.CentralityFunction,Options.NegativeWeightPolicy,Options.NonfinitePolicy));
FileMat = bst_history('add',FileMat,'compute',Options.TimeAxisPolicy);
if FillMap && nNodes < nSources
    FileMat = bst_history('add',FileMat,'compute', ...
        'Display only: nearest sampled source in Euclidean 3D coordinates; see Options.DisplayToNode.');
end
ResultFile = bst_process('GetNewFilename',OutputDir,FileTag);
bst_save(ResultFile,FileMat,'v7');
db_add_data(iStudyOut,ResultFile,FileMat);
db_save();
OutputFiles = {file_short(ResultFile)};
end

%% ===== HELPERS =====
function [analysisTime,reference,info] = ValidateEpochTime(t,nDataSamples,reference,iInput)
% Validate physical sampling separately from the (possibly absolute) origin.
% No truncation, interpolation, or resampling is performed in this helper.
t = double(t(:)');
if numel(t) < 3 || numel(t) ~= nDataSamples || ...
        ~isreal(t) || any(~isfinite(t)) || any(diff(t) <= 0)
    error('wPLI:Time', ...
        'Input %d has an invalid time axis: %d timestamps for %d data samples.', ...
        iInput,numel(t),nDataSamples);
end
nSamples = numel(t);
% Endpoint slope reduces sensitivity to roundoff in absolute timestamps.
dt = (t(end)-t(1))/(nSamples-1);
relativeTime = t-t(1);
localGrid = (0:nSamples-1)*dt;
% Include the precision of the original (potentially large) timestamps.
tolerance = max([1e-10,dt*1e-6,16*eps(max(abs(t)))]);
if tolerance > dt*0.01
    error('wPLI:TimePrecision', ...
        'Input %d timestamps have insufficient precision relative to the sample interval.',iInput);
end
if any(abs(diff(t)-dt) > tolerance) || ...
        any(abs(relativeTime-localGrid) > tolerance)
    error('wPLI:NonuniformTime', ...
        'Input %d is not uniformly sampled (estimated rate %.12g Hz). Check its time axis.', ...
        iInput,1/dt);
end
if isempty(reference)
    reference = struct('nSamples',nSamples,'dt',dt,'tolerance',tolerance);
else
    if nSamples ~= reference.nSamples
        error('wPLI:EpochLength', ...
            ['Input %d has %d samples; input 1 has %d samples. ' ...
             'Use a consistent epoch length before running this process; no samples were trimmed.'], ...
            iInput,nSamples,reference.nSamples);
    end
    commonTolerance = max(tolerance,reference.tolerance);
    if abs(dt-reference.dt) > max(dt,reference.dt)*1e-6
        error('wPLI:SamplingRate', ...
            ['Input %d has sampling rate %.12g Hz; input 1 has %.12g Hz. ' ...
             'Resample the inputs to one rate before this process.'], ...
            iInput,1/dt,1/reference.dt);
    end
    if any(abs(relativeTime-(0:nSamples-1)*reference.dt) > commonTolerance)
        error('wPLI:TimeGrid', ...
            ['Input %d differs from the reference relative sampling grid by more than %.3g s. ' ...
             'This is not just a start-time offset; check sampling and epoch definitions.'], ...
            iInput,commonTolerance);
    end
    reference.tolerance = commonTolerance;
end
analysisTime = (0:reference.nSamples-1)*reference.dt;
info = struct('OriginalBounds',[t(1),t(end)], ...
    'SampleCount',nSamples,'SamplingRate',1/dt);
end

function value = ReadOption(sProcess,name,defaultValue)
value = defaultValue;
if isfield(sProcess.options,name) && isfield(sProcess.options.(name),'Value')
    candidate = sProcess.options.(name).Value;
    if iscell(candidate) && ~isempty(candidate), candidate = candidate{1}; end
    if ~isempty(candidate), value = candidate; end
end
end

function indices = SelectFrequencyBins(frequencies,step)
frequencies = frequencies(:)';
if isempty(frequencies)
    error('wPLI:Frequency','No Fourier frequency bins were returned.');
end
if step == 0 || numel(frequencies) == 1
    indices = 1:numel(frequencies);
    return;
end
targets = frequencies(1):step:frequencies(end);
indices = zeros(size(targets));
for k = 1:numel(targets)
    [~,indices(k)] = min(abs(frequencies-targets(k)));
end
indices = unique(indices,'stable');
end

function settings = GetCentralitySettings(implementation,negativePolicy)
settings = struct();
switch implementation
    case 'original'
        settings.Function = 'eigenvector_centrality_und';
        settings.Solver = 'eig if n < 1000; otherwise eigs(sparse(A)) defaults, then max(diag(D))';
        settings.Normalization = 'abs(V(:,idx)); no additional normalization';
        settings.NegativeWeightPolicy = 'keep';
        settings.NonfinitePolicy = 'NaNs propagate through frequency averaging, then become zero before centrality; Inf is not modified.';
        settings.DiagonalPolicy = 'preserve after NaN replacement';
        settings.SymmetryPolicy = 'preserve input matrix';
    case 'updated'
        settings.Function = 'ComputeCentrality';
        settings.Solver = 'eig if n < 1000; otherwise eigs(A,1,''la'') with explicit tolerance/start and convergence check';
        settings.Normalization = 'L2 norm; absolute largest-algebraic-eigenvalue eigenvector';
        settings.NegativeWeightPolicy = negativePolicy;
        settings.NonfinitePolicy = 'Omit nonfinite estimates in frequency averaging; unavailable graph edges become zero.';
        settings.DiagonalPolicy = 'zero for centrality';
        settings.SymmetryPolicy = '(A+A'')/2';
    otherwise
        error('wPLI:Options','Unknown centrality implementation: %s.',implementation);
end
end

function [sumA,countA] = AccumulateConnectivity(sumA,countA,A,implementation)
switch implementation
    case 'original'
        % Preserve mean(A,3) NaN propagation from the original process.
        sumA = sumA + A;
        countA = countA + 1;
    case 'updated'
        valid = isfinite(A);
        A(~valid) = 0;
        sumA = sumA + A;
        countA = countA + valid;
    otherwise
        error('wPLI:Options','Unknown centrality implementation: %s.',implementation);
end
end

function ec = ComputeSelectedCentrality(A,implementation,negativePolicy)
switch implementation
    case 'original'
        % This is the original preparation: NaNs only, no other changes.
        A(isnan(A)) = 0;
        ec = eigenvector_centrality_und(A);
    case 'updated'
        ec = ComputeCentrality(A,negativePolicy);
    otherwise
        error('wPLI:Options','Unknown centrality implementation: %s.',implementation);
end
end

function v = eigenvector_centrality_und(CIJ)
% Original embedded implementation, unchanged computationally.
n = length(CIJ);
if n < 1000
    [V,D] = eig(CIJ);
else
    [V,D] = eigs(sparse(CIJ));
end
[~,idx] = max(diag(D));
ec = abs(V(:,idx));
v = reshape(ec, length(ec), 1);
end

function ec = ComputeCentrality(A,negativePolicy)
A = double(A);
if ~ismatrix(A) || size(A,1) ~= size(A,2) || ~isreal(A)
    error('wPLI:Graph','Centrality requires a real square connectivity matrix.');
end
n = size(A,1);
A(~isfinite(A)) = 0;
A = (A+A')/2;
A(1:n+1:end) = 0;
if strcmpi(negativePolicy,'zero'), A(A < 0) = 0; end
if ~any(A(:))
    ec = zeros(n,1);
    return;
end
% Largest algebraic eigenvalue, not largest absolute eigenvalue.
if n < 1000
    [V,D] = eig(A);
    [~,k] = max(real(diag(D)));
    v = V(:,k);
else
    opts.issym = true;
    opts.isreal = true;
    opts.tol = 1e-8;
    opts.maxit = 2000;
    opts.v0 = (1:n)' / norm((1:n)');
    [v,~,flag] = eigs(A,1,'la',opts);
    if flag ~= 0
        error('wPLI:Graph','Centrality eigensolver did not converge.');
    end
end
ec = abs(real(v));
ec = ec / norm(ec);
end

function map = NearestSourceMap(allPositions,sourceIndices)
% Bounded-memory Euclidean nearest-neighbor mapping without extra toolboxes.
% Display approximation only; not an anatomical/geodesic interpolation.
selected = allPositions(sourceIndices,:);
map = zeros(size(allPositions,1),1);
blockSize = max(1,min(256,floor(2e6/size(selected,1))));
selectedNorm = sum(selected.^2,2)';
for first = 1:blockSize:size(allPositions,1)
    rows = first:min(first+blockSize-1,size(allPositions,1));
    p = allPositions(rows,:);
    distanceSquared = bsxfun(@plus,sum(p.^2,2),selectedNorm) - 2*(p*selected');
    [~,map(rows)] = min(distanceSquared,[],2);
end
% Preserve sampled points exactly, including coincident source positions.
map(sourceIndices) = (1:numel(sourceIndices))';
end
