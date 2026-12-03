function [out, info] = SpikeScout_NormalizationC(action, X, arg, options)
% Fit two robust run scales, or apply them to ONE C-by-T epoch.
% fit:   stats = SpikeScout_NormalizationC('fit', runCT, channelTypes, opts)
% apply: epoch = SpikeScout_NormalizationC('apply', epochCT, stats)
% Estimator: median(channel-wise 1.4826022185*MAD) within each sensor type.
% Channel-wise MADs only ESTIMATE the two shared scales used on the inputs.

if nargin < 4, options = struct(); end
assert(isnumeric(X) && isreal(X) && ismatrix(X) && ~isempty(X), ...
    'NormalizationC:Input','Input must be a nonempty C-by-T real matrix.');
X = double(X);
switch lower(char(action))
    case 'fit'
        types = cellstr(arg); types = types(:);
        types = cellfun(@(v) lower(strtrim(v)),types,'UniformOutput',false);
        types(ismember(types,{'megmag','magnetometer'})) = {'mag'};
        types(ismember(types,{'megplanar','meggrad','gradiometer'})) = {'grad'};
        assert(numel(types)==size(X,1) && all(ismember(types,{'mag','grad'})), ...
            'NormalizationC:Types','Supply one verified mag/grad type per channel.');
        if ~isfield(options,'goodSamples'), options.goodSamples = true(1,size(X,2)); end
        if ~isfield(options,'badChannelMask'), options.badChannelMask = false(size(X,1),1); end
        if ~isfield(options,'minimumCleanSamples'), options.minimumCleanSamples = 1000; end
        if ~isfield(options,'clipLimit'), options.clipLimit = Inf; end
        mask = options.goodSamples; bad = options.badChannelMask;
        assert(islogical(mask) && isvector(mask) && numel(mask)==size(X,2), ...
            'NormalizationC:Mask','goodSamples must be a logical time mask.');
        assert(islogical(bad) && isvector(bad) && numel(bad)==size(X,1), ...
            'NormalizationC:Mask','badChannelMask must be a logical channel mask.');
        assert(isscalar(options.minimumCleanSamples) && isfinite(options.minimumCleanSamples) && ...
            options.minimumCleanSamples>=2 && options.minimumCleanSamples==floor(options.minimumCleanSamples), ...
            'NormalizationC:Options','minimumCleanSamples must be an integer >=2.');
        assert(isscalar(options.clipLimit) && ~isnan(options.clipLimit) && options.clipLimit>0, ...
            'NormalizationC:Options','clipLimit must be positive (Inf disables clipping).');
        mask = mask(:).'; bad = bad(:);
        channelScale = nan(size(X,1),1);
        for c = find(~bad).'
            v = X(c,mask); v = v(isfinite(v));
            if numel(v) >= options.minimumCleanSamples
                channelScale(c) = 1.482602218505602 * median(abs(v-median(v)));
            end
        end
        usable = ~bad & isfinite(channelScale) & channelScale>0;
        isMag = strcmp(types,'mag'); isGrad = strcmp(types,'grad');
        assert(any(usable & isMag) && any(usable & isGrad), ...
            'NormalizationC:Scale','Each type needs a good nonconstant channel with enough clean samples.');
        out = struct('version','run_type_robust_v1', ...
            'estimator','median_of_good_channel_normal_consistent_MADs', ...
            'channelTypes',{types},'channelRobustScale',channelScale, ...
            'scaleMag',median(channelScale(usable & isMag)), ...
            'scaleGrad',median(channelScale(usable & isGrad)), ...
            'badChannelMask',bad,'usableScaleChannels',usable, ...
            'nScaleSamples',sum(mask),'minimumCleanSamples',options.minimumCleanSamples, ...
            'clipLimit',options.clipLimit,'centering','per_channel_epoch_median', ...
            'badChannelPolicy','zero_after_epoch_centering','usesLabels',false);
        info = out;
    case 'apply'
        s = arg;
        assert(isstruct(s) && isfield(s,'version') && strcmp(s.version,'run_type_robust_v1'), ...
            'NormalizationC:Version','Expected run_type_robust_v1 statistics.');
        assert(size(X,1)==numel(s.channelTypes), ...
            'NormalizationC:Channels','Epoch channel order/count must match the fitted run.');
        assert(all(isfinite([s.scaleMag s.scaleGrad])) && all([s.scaleMag s.scaleGrad]>0), ...
            'NormalizationC:Scale','Run scales must be finite and positive.');
        assert(all(all(isfinite(X(~s.badChannelMask,:)))), ...
            'NormalizationC:Nonfinite','A good channel contains nonfinite epoch samples.');
        center = median(X,2);
        denom = repmat(s.scaleMag,size(X,1),1);
        denom(strcmp(s.channelTypes,'grad')) = s.scaleGrad;
        out = bsxfun(@rdivide,bsxfun(@minus,X,center),denom);
        out(s.badChannelMask,:) = 0;
        nClipped = sum(abs(out(:))>s.clipLimit);
        if isfinite(s.clipLimit), out = max(-s.clipLimit,min(s.clipLimit,out)); end
        out = single(out);
        info = struct('epochMedian',center,'nClipped',nClipped);
    otherwise
        error('NormalizationC:Action','Action must be fit or apply.');
end
end
