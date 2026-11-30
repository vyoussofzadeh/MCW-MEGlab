classdef PermuteHW1_to_1WH < nnet.layer.Layer
    methods
        function layer = PermuteHW1_to_1WH(name)
            if nargin<1, name = "permHW1_to_1WH"; end
            layer.Name = char(name);
        end
        function Y = predict(~, X)
            % X: [H W 1 N] -> Y: [1 W H N]
            [H,W,~,N] = size(X);
            Y = permute(X, [3 2 1 4]);  % [1 W H N]
            Y = reshape(Y, [1, W, H, N]);
        end
    end
end
