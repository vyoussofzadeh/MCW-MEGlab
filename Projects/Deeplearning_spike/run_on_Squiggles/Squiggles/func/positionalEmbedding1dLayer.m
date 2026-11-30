classdef positionalEmbedding1dLayer < nnet.layer.Layer
    % Learnable [dModel x nTok] positional embedding added to tokens.

    properties (Learnable)
        E   % single, size [dModel x nTok]
    end

    methods
        function layer = positionalEmbedding1dLayer(dModel, nTok, varargin)
            p = inputParser; addParameter(p,'Name',"pos"); parse(p,varargin{:});
            layer.Name = p.Results.Name;
            layer.E = single(randn(dModel, nTok) * 0.02);
        end

        function Z = predict(layer, X)
            % X: dlarray or numeric of size [dModel x nTok x B]
            Z = layer.addPos(X);
        end

        function Z = forward(layer, X)
            % Called during training by trainNetwork
            Z = layer.addPos(X);
        end
    end

    methods (Access = private)
        function Z = addPos(layer, X)
            sz = size(X);
            if numel(sz) < 3, sz(3) = 1; end        % ensure batch dim
            E = layer.E;
            if sz(3) > 1
                % expand E across batch
                E = repmat(E, 1, 1, sz(3));
            end
            Z = X + E;                               % broadcasting-safe
        end
    end
end
