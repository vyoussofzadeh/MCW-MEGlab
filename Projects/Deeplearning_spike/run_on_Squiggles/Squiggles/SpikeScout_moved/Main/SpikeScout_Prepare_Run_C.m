function R = SpikeScout_Prepare_Run_C(rawFile, options)
% Read/filter ONE continuous FIF, then fit its two sensor-type scales.
% Requires FieldTrip. No epoch labels are used in scale estimation.
if nargin < 2, options = struct(); end
o = defaults(options);
assert(exist('ft_preprocessing','file')==2, ...
    'NormalizationC:FieldTrip','Add FieldTrip and run ft_defaults first.');
assert(isfile(rawFile),'NormalizationC:Raw','Missing continuous recording: %s',rawFile);
h = ft_read_header(rawFile);
assert(h.Fs>2*o.bpFreq(2),'NormalizationC:Sampling','Native sampling rate is too low.');
% Reject known bandwidth loss. Unknown header fields are recorded as NaN.
hi = header_value(h,'highpass'); lo = header_value(h,'lowpass');
assert(~isfinite(hi) || hi<=o.bpFreq(1), ...
    'NormalizationC:Bandwidth','Source was already high-pass filtered above the requested cutoff.');
assert(~isfinite(lo) || lo>=o.bpFreq(2), ...
    'NormalizationC:Bandwidth','Source was already low-pass filtered below the requested cutoff.');
% Process full-length recordings in small CHANNEL batches. This reduces the
% large native-rate filtfilt temporaries while retaining each full time series.
labels = string(ft_channelselection('MEG', h.label));
labels = labels(:);
keys = channel_keys(labels);
assert(numel(labels)==306 && numel(unique(keys))==306 && ...
    all(~cellfun(@isempty,regexp(cellstr(keys),'^MEG\d{3}[123]$','once'))), ...
    'NormalizationC:Channels','Expected 306 unique Neuromag MEG channels.');
if ~isempty(o.channelLabels)
    [found,order] = ismember(channel_keys(o.channelLabels),keys);
    assert(all(found) && numel(order)==306 && numel(unique(order))==306, ...
        'NormalizationC:Channels','Expected channel labels do not match the FIF.');
    labels = labels(order);
    keys = keys(order);
end
% Read the native samples once. Keep filtering and resampling in channel
% batches to limit working arrays while using the same full-run time grid.
readCfg = [];
readCfg.dataset = char(rawFile);
readCfg.continuous = 'yes';
readCfg.channel = cellstr(labels);
readCfg.bpfilter = 'no';
readCfg.dftfilter = 'no';
fprintf('Reading native MEG samples once from %s\n', readCfg.dataset);
raw = ft_preprocessing(readCfg);
assert(numel(raw.trial)==1, ...
    'NormalizationC:Trials','Expected one full continuous recording.');
[found,nativeOrder] = ismember(keys,channel_keys(raw.label));
assert(all(found) && numel(raw.label)==numel(labels) && ...
    size(raw.trial{1},1)==numel(labels) && abs(raw.fsample-h.Fs)<1e-8, ...
    'NormalizationC:Read','The native recording channel labels or sample rate changed.');

filterCfg = [];
filterCfg.bpfilter = 'yes';
filterCfg.bpfreq = o.bpFreq;
filterCfg.bpfiltord = o.bpOrder;
filterCfg.bpfilttype = 'but';
filterCfg.bpfiltdir = 'twopass';
filterCfg.padding = 0;
if strcmp(o.lineNoiseMethod,'dft')
    filterCfg.dftfilter = 'yes';
    filterCfg.dftfreq = o.lineFrequency;
end

X = [];
timeReference = [];
for first = 1:o.channelBatchSize:numel(labels)
    rows = first:min(first+o.channelBatchSize-1,numel(labels));
    fprintf('Filtering/resampling in-memory channels %d-%d of %d\n', ...
        rows(1),rows(end),numel(labels));
    sourceRows = nativeOrder(rows);
    batchRaw = [];
    batchRaw.label = raw.label(sourceRows);
    batchRaw.fsample = raw.fsample;
    batchRaw.time = raw.time;
    batchRaw.trial = {raw.trial{1}(sourceRows,:)};
    if isfield(raw,'sampleinfo')
        batchRaw.sampleinfo = raw.sampleinfo;
    end
    batch = ft_preprocessing(filterCfg,batchRaw);
    clear batchRaw
    if abs(batch.fsample-o.Fs)>1e-8
        cfg = [];
        cfg.resamplefs = o.Fs;
        cfg.detrend = 'no';
        cfg.demean = 'no';
        batch = ft_resampledata(cfg,batch);
    end
    [found,order] = ismember(keys(rows),channel_keys(batch.label));
    assert(all(found) && numel(batch.label)==numel(rows) && ...
        abs(batch.fsample-o.Fs)<1e-8, ...
        'NormalizationC:Batch','Channel batch labels or sample rate changed.');
    times = double(batch.time{1}(:)');
    if isempty(X)
        timeReference = times;
        X = zeros(numel(labels),size(batch.trial{1},2),'double');
    end
    assert(numel(times)==size(X,2) && ...
        isequal(size(batch.trial{1}),[numel(rows),size(X,2)]) && ...
        all(abs(times-timeReference)<1e-8), ...
        'NormalizationC:Batch','Resampled time grids differ between channel batches.');
    X(rows,:) = double(batch.trial{1}(order,:));
    clear batch
end
clear raw readCfg filterCfg timeReference times cfg
types = repmat("grad",306,1); types(endsWith(keys,"1")) = "mag";
assert(sum(types=="mag")==102 && sum(types=="grad")==204, ...
    'NormalizationC:Types','Expected 102 magnetometers and 204 planar gradiometers.');
badNames = channel_keys(o.badChannels);
badNames(strlength(badNames)==0) = [];
assert(all(ismember(badNames,keys)),'NormalizationC:BadChannels','A supplied bad MEG channel was not found.');
headerBad = strings(0,1);
try, headerBad = [headerBad; string(h.orig.info.bads(:))]; catch, end
try, headerBad = [headerBad; string(h.orig.raw.info.bads(:))]; catch, end
headerBad = channel_keys(headerBad);
% A FIF bad list can also contain EEG/EOG channels, which are not inputs here.
badNames = unique([badNames;headerBad(ismember(headerBad,keys))]);
bad = ismember(keys,badNames);

lineNoiseSpec = struct('method',o.lineNoiseMethod,'frequencyHz',o.lineFrequency);
if strcmp(o.lineNoiseMethod,'notch')
    [X,notchSpec] = SpikeScout_Notch60_C(X,o.Fs,bad);
    lineNoiseSpec.notch = rmfield(notchSpec,'productionDefault');
end
t = (0:size(X,2)-1)/o.Fs;
good = t>=o.edgeGuardSec & t<=t(end)-o.edgeGuardSec;
for k=1:size(o.excludedIntervalsSec,1)
    good = good & ~(t>=o.excludedIntervalsSec(k,1) & t<=o.excludedIntervalsSec(k,2));
end
good = good & all(isfinite(X(~bad,:)),1);
fitOpts = struct('goodSamples',good,'badChannelMask',bad, ...
    'minimumCleanSamples',o.minimumCleanSamples,'clipLimit',o.clipLimit);
stats = SpikeScout_NormalizationC('fit',X,types,fitOpts);
R = struct('data',X,'Fs',o.Fs,'channelLabels',labels,'channelTypes',types, ...
    'goodSamples',good,'normalization',stats,'rawFile',char(rawFile), ...
    'options',o,'lineNoiseSpec',lineNoiseSpec, ...
    'nativeFs',double(h.Fs),'nativeHeaderHighpass',hi,'nativeHeaderLowpass',lo);
end

function o = defaults(in)
o = struct('Fs',200,'bpFreq',[1 70],'bpOrder',4,'lineFrequency',60, ...
    'lineNoiseMethod','','notchBandHz',[],'notchDesignOrder',[], ...
    'edgeGuardSec',5,'minimumCleanSamples',1000,'clipLimit',Inf, ...
    'channelBatchSize',16,'channelLabels',strings(0,1),'badChannels',strings(0,1), ...
    'excludedIntervalsSec',zeros(0,2));
f = fieldnames(in);
for k=1:numel(f)
    assert(isfield(o,f{k}),'NormalizationC:Options','Unknown preprocessing option: %s',f{k});
    o.(f{k}) = in.(f{k});
end
assert(isscalar(o.channelBatchSize) && isfinite(o.channelBatchSize) && ...
    o.channelBatchSize>=1 && o.channelBatchSize<=306 && ...
    o.channelBatchSize==floor(o.channelBatchSize), ...
    'NormalizationC:Options','channelBatchSize must be an integer from 1 to 306.');
assert(isscalar(o.Fs) && isfinite(o.Fs) && o.Fs==200, ...
    'NormalizationC:Options','Keep Fs=200 for the existing architecture.');
assert((isequal(o.bpFreq,[1 70]) || isequal(o.bpFreq,[5 50])) && ...
    isscalar(o.bpOrder) && o.bpOrder==4, ...
    'NormalizationC:Options','Experiment C uses a fourth-order Butterworth filter at 1-70 Hz or 5-50 Hz.');
assert(isscalar(o.edgeGuardSec) && isfinite(o.edgeGuardSec) && o.edgeGuardSec>=0, ...
    'NormalizationC:Options','edgeGuardSec must be finite and nonnegative.');
assert(isscalar(o.lineFrequency) && ismember(o.lineFrequency,[0 50 60]), ...
    'NormalizationC:Options','lineFrequency must be 0 (disabled), 50, or 60.');
% Specifications saved before notch support used lineFrequency alone.
if isempty(o.lineNoiseMethod)
    if o.lineFrequency==0
        o.lineNoiseMethod='none';
    else
        o.lineNoiseMethod='dft';
    end
end
assert(any(strcmp(o.lineNoiseMethod,{'none','dft','notch'})), ...
    'NormalizationC:Options','lineNoiseMethod must be none, dft, or notch.');
o.lineNoiseMethod=char(o.lineNoiseMethod);
switch o.lineNoiseMethod
    case 'notch'
        assert(o.lineFrequency==60,'NormalizationC:Options','The validated notch targets 60 Hz.');
        if isempty(o.notchBandHz), o.notchBandHz=[59 61]; end
        if isempty(o.notchDesignOrder), o.notchDesignOrder=2; end
        assert(isequal(o.notchBandHz,[59 61]) && isequal(o.notchDesignOrder,2), ...
            'NormalizationC:Options','Use the tested 59-61 Hz notch with Butterworth design order 2.');
    case 'dft'
        assert(o.lineFrequency>0,'NormalizationC:Options','DFT requires a positive line frequency.');
    case 'none'
        o.lineFrequency=0;
end
if ~strcmp(o.lineNoiseMethod,'notch')
    o.notchBandHz=[];
    o.notchDesignOrder=[];
end
v=o.excludedIntervalsSec;
assert(isnumeric(v) && size(v,2)==2 && all(isfinite(v(:))) && ...
    all(v(:,1)>=0) && all(v(:,2)>=v(:,1)), ...
    'NormalizationC:Options','QC intervals must be N-by-2 local seconds [start end].');
end

function k = channel_keys(v)
v=string(v); k = regexprep(upper(strtrim(v(:))),'\s+','');
end

function v = header_value(h,name)
v=NaN;
try, v=double(h.orig.info.(name)); catch, end
if ~isfinite(v), try, v=double(h.orig.raw.info.(name)); catch, end, end
end
