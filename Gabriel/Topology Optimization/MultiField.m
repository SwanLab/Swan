classdef MultiField < DesignVariable
    properties (GetAccess = public, SetAccess = private)
        fields
    end
    properties (Access = private)
        plotting
        plotter
    end
    methods (Access = public)
        function obj = MultiField(cParams)
            obj.fields     = cParams.fields;
            obj.nVariables = numel(cParams.fields);
            cParams.fun    = obj.createJoinedFunction();
            obj.init(cParams);
            obj.createPlotter(cParams);
        end
        function fun = obtainDomainFunction(obj)
            fun = obj.fields;
        end
        function n = obtainNumberVariables(obj)
            n = obj.nVariables;
        end
        function fixedDofs = getFixedDofs(obj)
            fixedDofs = obj.isFixed;
        end
        function update(obj,value)
            nNodes = numel(obj.fields{1}.fValues);
            values = reshape(value,nNodes,obj.nVariables);
            for i = 1:obj.nVariables
                obj.fields{i}.setFValues(values(:,i));
            end
            obj.fun.setFValues(value(:));
        end
        function plot(obj)
            if obj.plotting
                obj.plotter.plot();
            end
        end
    end
    methods (Access = private)
        function fun = createJoinedFunction(obj)
            values = cellfun(@(f) f.fValues(:),obj.fields,'UniformOutput',false);
            fun    = obj.fields{1}.copy();
            fun.setFValues(vertcat(values{:}));
        end
        function createPlotter(obj,cParams)
            obj.plotting = cParams.plotting;
            if obj.plotting
                obj.plotter = Plotter.create(obj);
            end
        end
    end
end