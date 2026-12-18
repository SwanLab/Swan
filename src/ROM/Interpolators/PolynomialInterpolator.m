classdef PolynomialInterpolator < handle
    % Least-squares fit of the samples with one tensor-product Lagrange
    % polynomial (TensorLagrangeBasis) over the bounding box of the
    % training parameters.
    %
    %   s.params = X;    % [nSamples x nParam]
    %   s.values = Y;    % [nSamples x nValues]
    %   s.degree = 8;    % optional, per parameter
    %   interp = PolynomialInterpolator(s);   % or InterpolatorFactory.create(s)
    %   y  = interp.evaluate(mu);             % mu: [nPts x nParam] -> [nValues x nPts]
    %   dy = interp.evaluateGradient(mu);     %                     -> [nValues x nParam x nPts]

    properties (GetAccess = public, SetAccess = private)
        nParam
        degree
        fitResidual   % relative least-squares residual at the samples
    end

    properties (Access = private)
        basis
        coeffs        % [nPoly x nValues]
        scale         % [nParam x 1], d xi / d mu
        shift         % [nParam x 1]
    end

    methods (Access = public)

        function obj = PolynomialInterpolator(cParams)
            obj.init(cParams);
            obj.fit(cParams.params, cParams.values);
        end

        function y = evaluate(obj, mu)
            xi = obj.toReference(mu);
            y  = obj.coeffs' * obj.basis.evaluate(xi);
        end

        function dy = evaluateGradient(obj, mu)
            xi   = obj.toReference(mu);
            nPts = size(xi,2);
            dN   = obj.basis.evaluateGradient(xi) .* obj.scale';   % chain rule to mu
            dy   = obj.coeffs' * reshape(dN, size(dN,1), []);
            dy   = reshape(dy, [], obj.nParam, nPts);
        end

    end

    methods (Access = private)

        function init(obj, cParams)
            obj.nParam = size(cParams.params, 2);
            obj.degree = 8;
            if isfield(cParams,'degree'), obj.degree = cParams.degree; end
            obj.basis = TensorLagrangeBasis(obj.nParam, obj.degree);
        end

        function fit(obj, X, Y)
            nSamples = size(X,1);
            if size(Y,1) ~= nSamples
                error('PolynomialInterpolator:size', ...
                    '%d parameter samples but %d value samples.', nSamples, size(Y,1));
            end
            if nSamples < obj.basis.nBasis
                error('PolynomialInterpolator:degree', ['%d samples cannot fit a degree-%d ' ...
                    'polynomial in %d parameters (%d coefficients). Lower the degree.'], ...
                    nSamples, obj.degree, obj.nParam, obj.basis.nBasis);
            end
            obj.computeScaling(X);
            A = obj.basis.evaluate(obj.toReference(X))';             % [nSamples x nPoly]
            obj.coeffs      = A \ Y;
            obj.fitResidual = norm(A*obj.coeffs - Y,'fro') / norm(Y,'fro');
        end

        function computeScaling(obj, X)
            xMin  = min(X,[],1)';
            range = max(X,[],1)' - xMin;
            if any(range <= 0)
                error('PolynomialInterpolator:range', ...
                    'Parameter(s) %s take a single value in the training set.', mat2str(find(range<=0)'));
            end
            obj.scale = 2 ./ range;
            obj.shift = -2*xMin ./ range - 1;
        end

        function xi = toReference(obj, mu)
            % mu: [nPts x nParam] -> xi: [nParam x nPts] in [-1,1]
            if size(mu,2) ~= obj.nParam
                error('PolynomialInterpolator:dim', ...
                    'Expected parameters of size [nPts x %d], got [%d x %d].', ...
                    obj.nParam, size(mu,1), size(mu,2));
            end
            xi = obj.scale .* mu' + obj.shift;
        end

    end

end
