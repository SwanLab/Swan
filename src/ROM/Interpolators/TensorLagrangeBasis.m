classdef TensorLagrangeBasis < handle
    % Tensor-product Lagrange polynomial basis of a given degree on the
    % reference box [-1,1]^d, for any number of dimensions d.
    %
    % The 1D nodes are Chebyshev-Gauss-Lobatto points (as in LineDegree8 /
    % QuadrilateralDegree8), so for d = 1,2 and degree 8 it spans the same
    % space as those elements.
    %
    %   b  = TensorLagrangeBasis(d, degree);
    %   N  = b.evaluate(xi);           % xi: [d x nPts] -> N:  [nBasis x nPts]
    %   dN = b.evaluateGradient(xi);   %                 -> dN: [nBasis x d x nPts]

    properties (GetAccess = public, SetAccess = private)
        ndim
        degree
        nBasis
        nodes1D
        multiIndex   % [nBasis x d], 1D node index per dimension
    end

    methods (Access = public)

        function obj = TensorLagrangeBasis(ndim, degree)
            obj.ndim    = ndim;
            obj.degree  = degree;
            k           = (0:degree)';
            obj.nodes1D = -cos(pi*k/max(degree,1));
            if degree == 0, obj.nodes1D = 0; end
            obj.multiIndex = obj.computeMultiIndex();
            obj.nBasis     = size(obj.multiIndex,1);
        end

        function N = evaluate(obj, xi)
            obj.checkInput(xi);
            N = ones(obj.nBasis, size(xi,2));
            for d = 1:obj.ndim
                L = obj.lagrange1D(xi(d,:));                 % [p+1 x nPts]
                N = N .* L(obj.multiIndex(:,d),:);
            end
        end

        function dN = evaluateGradient(obj, xi)
            obj.checkInput(xi);
            nPts = size(xi,2);
            L  = cell(1,obj.ndim);
            dL = cell(1,obj.ndim);
            for d = 1:obj.ndim
                L{d}  = obj.lagrange1D(xi(d,:));
                dL{d} = obj.lagrangeDerivative1D(xi(d,:));
            end
            dN = ones(obj.nBasis, obj.ndim, nPts);
            for k = 1:obj.ndim          % derivative direction
                for d = 1:obj.ndim      % factor
                    if d == k
                        f = dL{d}(obj.multiIndex(:,d),:);
                    else
                        f = L{d}(obj.multiIndex(:,d),:);
                    end
                    dN(:,k,:) = dN(:,k,:) .* reshape(f, obj.nBasis, 1, nPts);
                end
            end
        end

    end

    methods (Access = private)

        function idx = computeMultiIndex(obj)
            g = cell(1, obj.ndim);
            [g{:}] = ndgrid(1:obj.degree+1);
            idx = reshape(cat(obj.ndim+1, g{:}), [], obj.ndim);   % first dim fastest
        end

        function L = lagrange1D(obj, s)
            x = obj.nodes1D;
            n = numel(x);
            L = ones(n, numel(s));
            for i = 1:n
                for j = [1:i-1, i+1:n]
                    L(i,:) = L(i,:) .* (s - x(j)) / (x(i) - x(j));
                end
            end
        end

        function dL = lagrangeDerivative1D(obj, s)
            % l_i'(s) = sum_{k~=i} 1/(x_i-x_k) prod_{j~=i,k} (s-x_j)/(x_i-x_j)
            x  = obj.nodes1D;
            n  = numel(x);
            dL = zeros(n, numel(s));
            for i = 1:n
                for k = [1:i-1, i+1:n]
                    term = ones(1, numel(s)) / (x(i) - x(k));
                    for j = setdiff(1:n, [i k])
                        term = term .* (s - x(j)) / (x(i) - x(j));
                    end
                    dL(i,:) = dL(i,:) + term;
                end
            end
        end

        function checkInput(obj, xi)
            if size(xi,1) ~= obj.ndim
                error('TensorLagrangeBasis:dim', ...
                    'Expected points of size [%d x nPts], got [%d x %d].', ...
                    obj.ndim, size(xi,1), size(xi,2));
            end
        end

    end

end
