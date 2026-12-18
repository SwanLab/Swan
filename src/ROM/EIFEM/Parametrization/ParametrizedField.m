classdef ParametrizedField < handle
    % Matrix-valued field A(mu) of an arbitrary number of parameters,
    % built from training snapshots:
    %
    %   A(mu) ~ B * c(mu),  B = DEIM basis of the snapshots,
    %   c(mu) = interpolator (InterpolatorFactory) fitted to the DEIM
    %           coefficients of the snapshots.
    %
    %   s.snapshots    = S;          % [nEntries x nSamples], column i = A(mu_i)(:)
    %   s.params       = X;          % [nSamples x nParam]
    %   s.shape        = [nRow nCol];
    %   s.interpolator = struct('type','Polynomial','degree',8);
    %   f = ParametrizedField(s);
    %   A  = f.evaluate(mu);          % mu: [nPts x nParam] -> [nRow x nCol x nPts]
    %   dA = f.evaluateGradient(mu);  %                  -> [nRow x nCol x nParam x nPts]

    properties (GetAccess = public, SetAccess = private)
        deim
        interpolator
        shape
        nParam
        paramMin
        paramMax
    end

    methods (Access = public)

        function obj = ParametrizedField(cParams)
            obj.init(cParams);
            obj.fit(cParams);
        end

        function A = evaluate(obj, mu)
            c = obj.interpolator.evaluate(mu);                         % [nDeim x nPts]
            A = reshape(obj.deim.basis * c, obj.shape(1), obj.shape(2), []);
        end

        function dA = evaluateGradient(obj, mu)
            dc   = obj.interpolator.evaluateGradient(mu);              % [nDeim x nParam x nPts]
            nPts = size(dc,3);
            dA   = obj.deim.basis * reshape(dc, size(dc,1), []);
            dA   = reshape(dA, obj.shape(1), obj.shape(2), obj.nParam, nPts);
        end

    end

    methods (Access = private)

        function init(obj, cParams)
            obj.shape    = cParams.shape;
            obj.nParam   = size(cParams.params, 2);
            obj.paramMin = min(cParams.params,[],1)';
            obj.paramMax = max(cParams.params,[],1)';
        end

        function fit(obj, cParams)
            S = cParams.snapshots;
            if size(S,2) ~= size(cParams.params,1)
                error('ParametrizedField:size', '%d snapshots but %d parameter samples.', ...
                    size(S,2), size(cParams.params,1));
            end
            obj.deim = DEIM(S);
            B   = obj.deim.basis;
            idx = obj.deim.indices;
            coeff = B(idx,:) \ S(idx,:);                               % [nDeim x nSamples]

            s        = cParams.interpolator;
            s.params = cParams.params;
            s.values = coeff';
            obj.interpolator = InterpolatorFactory.create(s);
        end

    end

end
