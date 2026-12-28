classdef CoarseFunctionsFactory < handle

    methods (Static, Access = public)

        function obj = create(cParams)
            switch cParams.type
                case 'Continuous'
                    obj = CoarseFunctionsContinuous(cParams);
                case 'Discontinuous'
                    obj = CoarseFunctionsDiscontinuous(cParams);
                case 'ContinuousWeak'
                    obj = CoarseFunctionsContinuousWeak(cParams);
                otherwise
                    error('CoarseFunctionsFactory:type', 'Invalid coarse functions type %s.', cParams.type);
            end
        end

    end

end
