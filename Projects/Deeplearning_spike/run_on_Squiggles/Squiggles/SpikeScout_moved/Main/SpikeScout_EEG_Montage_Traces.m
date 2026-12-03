function [traces, labels, missing] = SpikeScout_EEG_Montage_Traces(dataCT, chanLabels, montageName, eegChannelMap)
% Build negative-up EEG traces in the specified montage order.
% dataCT is channels by samples. ECG and STI traces retain recorded polarity.
% eegChannelMap is an optional N-by-2 cell or string array of electrode and
% FIF channel labels. Explicit mappings take precedence over name matching.
% T3/T4/T5/T6 are accepted as aliases for T7/T8/P7/P8.
% Unavailable or ambiguous rows contain NaN and are reported in missing.

validateattributes(dataCT, {'numeric'}, {'real','2d'}, mfilename, 'dataCT');
if ischar(chanLabels) || isstring(chanLabels), chanLabels = cellstr(chanLabels); end
assert(iscellstr(chanLabels) && numel(chanLabels) == size(dataCT,1), ...
    'SpikeScout:EEGChannelLabels', 'Supply one channel label per data row.');

if nargin < 4 || isempty(eegChannelMap)
    eegChannelMap = cell(0,2);
elseif isstring(eegChannelMap)
    eegChannelMap = cellstr(eegChannelMap);
end
assert(iscellstr(eegChannelMap) && ismatrix(eegChannelMap) && size(eegChannelMap,2) == 2, ...
    'SpikeScout:EEGChannelMap', 'Use an N-by-2 array of electrode and FIF channel labels.');

labels = montage_labels(montageName);
rawKeys = channel_keys(chanLabels(:));
eegKeys = regexprep(rawKeys, '^eeg[_:-]*', '');
canonicalKeys = canonical_electrodes(eegKeys);
mapElectrodes = canonical_electrodes(regexprep(channel_keys(eegChannelMap(:,1)), '^eeg[_:-]*', ''));
mapChannels = channel_keys(eegChannelMap(:,2));
assert(~any(cellfun('isempty', mapElectrodes)) && ~any(cellfun('isempty', mapChannels)) && ...
    numel(unique(mapElectrodes)) == numel(mapElectrodes) && ...
    numel(unique(mapChannels)) == numel(mapChannels), ...
    'SpikeScout:EEGChannelMap', 'Use a unique FIF channel label for each mapped electrode.');

if ~isfloat(dataCT), dataCT = double(dataCT); end
traces = nan(numel(labels), size(dataCT,2), class(dataCT));
available = false(size(labels));
for k = 1:numel(labels)
    name = labels{k};
    parts = strsplit(name, '-');
    if numel(parts) == 2
        first = electrode_row(parts{1});
        second = electrode_row(parts{2});
        if isscalar(first) && isscalar(second)
            traces(k,:) = -(dataCT(first,:) - dataCT(second,:));
            available(k) = true;
        else
            row = find(strcmp(eegKeys, channel_keys({name})));
            if isscalar(row)
                traces(k,:) = -dataCT(row,:);
                available(k) = true;
            end
        end
    elseif strncmpi(name, 'ECG', 3) || strncmpi(name, 'STI', 3)
        row = find(strcmp(rawKeys, channel_keys({name})));
        if isscalar(row)
            traces(k,:) = dataCT(row,:);
            available(k) = true;
        end
    else
        row = electrode_row(name);
        if isscalar(row)
            traces(k,:) = -dataCT(row,:);
            available(k) = true;
        end
    end
end
missing = labels(~available);

    function row = electrode_row(name)
        key = channel_keys({name});
        canonicalKey = canonical_electrodes(key);
        mapped = find(strcmp(mapElectrodes, canonicalKey));
        if ~isempty(mapped)
            row = find(strcmp(rawKeys, mapChannels{mapped}));
        else
            row = find(strcmp(eegKeys, key));
            if isempty(row)
                row = find(strcmp(canonicalKeys, canonicalKey));
            end
        end
    end
end

function labels = montage_labels(montageName)
switch lower(char(montageName))
    case 'bipolar-negativeup'
        labels = {'Fp1-F7', 'F7-T7', 'T7-P7', 'P7-O1', ...
            'Fp1-F3', 'F3-C3', 'C3-P3', 'P3-O1', 'Fz-Cz', 'Cz-Pz', ...
            'Fp2-F8', 'F8-T8', 'T8-P8', 'P8-O2', ...
            'Fp2-F4', 'F4-C4', 'C4-P4', 'P4-O2', 'ECG064'};
    case {'eeg mcw montage negativeup', 'eegmcw montage negativeup'}
        labels = {'F7', 'T7', 'P7', 'O1', 'FP1', 'F3', 'C3', 'P3', ...
            'Fz', 'Cz', 'Pz', 'F8', 'T8', 'P8', 'O2', 'Fp2', 'F4', 'C4', 'P4', 'ECG064'};
    case 'transverse_negativeup'
        labels = {'Fp1-Fp2', 'F7-F3', 'F3-FZ', 'FZ-F4', 'F4-F8', ...
            'T9-T7', 'T7-C3', 'C3-Cz', 'Cz-C4', 'C4-T8', 'T8-T10', ...
            'P7-P3', 'P3-Pz', 'Pz-P4', 'P4-P8', 'O1-O2', 'ECG064', 'STI 014', 'STI101', 'STI102'};
    otherwise
        error('SpikeScout:EEGMontage', 'Unknown EEG montage: %s', char(montageName));
end
labels = labels(:);
end

function keys = channel_keys(labels)
keys = cellfun(@(s) regexprep(lower(s), '\s+', ''), labels, 'UniformOutput', false);
end

function keys = canonical_electrodes(keys)
keys(strcmp(keys,'t3')) = {'t7'};
keys(strcmp(keys,'t4')) = {'t8'};
keys(strcmp(keys,'t5')) = {'p7'};
keys(strcmp(keys,'t6')) = {'p8'};
end
