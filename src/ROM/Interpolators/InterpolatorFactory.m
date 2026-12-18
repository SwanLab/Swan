classdef InterpolatorFactory < handle
    % Creates an interpolator of vector-valued data of several parameters,
    % fitted to training samples in its constructor:
    %
    %   s.type   = 'Polynomial';   % type-specific options, e.g. s.degree
    %   s.params = X;              % [nSamples x nParam]
    %   s.values = Y;              % [nSamples x nValues]
    %   interp   = InterpolatorFactory.create(s);
    %
    % Every interpolator provides
    %   y  = interp.evaluate(mu);          % mu: [nPts x nParam] -> [nValues x nPts]
    %   dy = interp.evaluateGradient(mu);  %                     -> [nValues x nParam x nPts]

    methods (Static, Access = public)

        function obj = create(cParams)
            switch cParams.type
                case 'Polynomial'
                    obj = PolynomialInterpolator(cParams);
                otherwise
                    error('InterpolatorFactory:type', 'Invalid interpolator type %s.', cParams.type);
            end
        end

    end

end
