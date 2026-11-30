classdef Permute1WH_to_HW1 < nnet.layer.Layer
    methods
        function layer = Permute1WH_to_HW1(name)
            if nargin<1, name = "perm1WH_to_HW1"; end
            layer.Name = char(name);
        end
        function Y = predict(~, X)
            % X: [1 W H N] -> Y: [H W 1 N]
            [~,W,H,N] = size(X);
            Y = permute(X, [3 2 1 4]);  % [H W 1 N]
            Y = reshape(Y, [H, W, 1, N]);
        end
    end
end
