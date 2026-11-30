classdef LocallyConnected2dLayer < nnet.layer.Layer
    properties
        FilterSize
        NumFilters
        InputSize    % [H W C]
        HasBias (1,1) logical = true
    end
    properties (Learnable)
        % Weights: [kH kW C F Hout Wout]
        Weights
        Bias         % [1 1 F Hout Wout]
    end
    properties (SetAccess=private)
        Hout
        Wout
    end
    methods
        function layer = LocallyConnected2dLayer(filterSize, numFilters, inputSize, name, hasBias)
            if nargin<5, hasBias = true; end
            layer.Name       = char(name);
            layer.FilterSize = filterSize;
            layer.NumFilters = numFilters;
            layer.InputSize  = inputSize;
            layer.HasBias    = hasBias;

            H = inputSize(1); W = inputSize(2); C = inputSize(3);
            kH = filterSize(1); kW = filterSize(2);
            layer.Hout = H - kH + 1;
            layer.Wout = W - kW + 1;

            fanIn = kH*kW*C;
            layer.Weights = randn(kH, kW, C, numFilters, layer.Hout, layer.Wout, 'single') * sqrt(2/fanIn);
            if hasBias
                layer.Bias = zeros(1,1,numFilters, layer.Hout, layer.Wout, 'single');
            end
        end

        function Z = predict(layer, X)  % X: dlarray [H W C N]
            % Work in numeric to avoid dlarray reshape issues, then wrap back.
            Xg = extractdata(X);                         % numeric [H W C N]
            [~,~,~,N] = size(Xg);
            kH   = layer.FilterSize(1);
            kW   = layer.FilterSize(2);
            Hout = layer.Hout;
            Wout = layer.Wout;
            F    = layer.NumFilters;

            Zg = zeros(Hout, Wout, F, N, 'like', Xg);    % numeric accumulator

            for n = 1:N
                Xn = Xg(:,:,:,n);                        % [H W C]
                for i = 1:Hout
                    for j = 1:Wout
                        patch = Xn(i:i+kH-1, j:j+kW-1, :);             % [kH kW C]
                        v     = reshape(patch, [], 1);                 % [fanIn 1]
                        Wij   = reshape(layer.Weights(:,:,:,:,i,j), [], F);  % [fanIn F]
                        y     = v.' * Wij;                             % [1 F]
                        if layer.HasBias
                            b = reshape(layer.Bias(1,1,:,i,j), [1 F]); % [1 F]
                            y = y + b;
                        end
                        Zg(i,j,:,n) = reshape(y, 1, 1, F);
                    end
                end
            end

            Z = dlarray(Zg);  % wrap back into dlarray for the network
        end

    end
end
