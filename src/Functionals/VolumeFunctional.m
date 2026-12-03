classdef VolumeFunctional < handle
    properties (Access = private)
        mesh
        base
        test
        volumeFieldIndex
    end
    properties (Access = private)
        baseFun
        totalVolume
        massMatrix
        lumpedMass
    end
    methods (Access = public)
        function obj = VolumeFunctional(cParams)
            obj.init(cParams);
            obj.createBaseFunction();
            obj.createTotalVolume();
            obj.createMassMatrices();
        end
        function [J,dJ] = computeFunctionAndGradient(obj,x)
            xD = x.obtainDomainFunction();
            % J  = obj.computeFunction(xD{1});
            % dJ{1} = obj.computeGradient();
            iV = obj.volumeFieldIndex;
            dJ = obj.createZeroGradients(numel(xD));
            if numel(iV) == 1
                J      = obj.computeFunction(xD{iV});
                dJ{iV} = obj.computeGradient();
            else
                m1        = xD{iV(1)};
                m2        = xD{iV(2)};
                J         = 1 - obj.computeFunction(m1.*m2);
                dJ{iV(1)} = obj.computeSidesGradient(m2);
                dJ{iV(2)} = obj.computeSidesGradient(m1);
            end
        end
    end
    methods (Access = private)
        function init(obj,cParams)
            obj.mesh = cParams.mesh;
            obj.base = cParams.uMesh;
            obj.test = cParams.test;
            obj.volumeFieldIndex = 1;
            if isfield(cParams,'volumeFieldIndex')
                obj.volumeFieldIndex = cParams.volumeFieldIndex;
            end
        end
        function createBaseFunction(obj)
            s.trial     = LagrangianFunction.create(obj.mesh,1,obj.test.order);
            s.mesh      = obj.mesh;
            riszFilter  = FilterLump(s);
            f           = CharacteristicFunction.create(obj.base);
            obj.baseFun = riszFilter.compute(f,2);
        end
        function createTotalVolume(obj)
            dV = obj.baseFun;
            V  = Integrator.compute(dV,obj.mesh,2);
            obj.totalVolume = V;
        end
        function createMassMatrices(obj)
            if numel(obj.volumeFieldIndex) == 2
                M = IntegrateLHS(@(u,v) DP(v,u),obj.test,obj.test,obj.mesh,'Domain');
                obj.massMatrix = M;
                obj.lumpedMass = full(sum(M,2));
            end
        end
        function J = computeFunction(obj,x)
            b      = obj.baseFun;
            volume = Integrator.compute(x.*b,obj.mesh,2);
            J      = volume/obj.totalVolume;
        end
        function dJ = computeGradient(obj)
            dJ = copy(obj.baseFun);
            dJ.setFValues(dJ.fValues./obj.totalVolume);
        end
        function dJ = computeSidesGradient(obj,m)
            g  = -(obj.massMatrix*m.fValues(:))./obj.lumpedMass;
            dJ = copy(obj.baseFun);
            dJ.setFValues(g./obj.totalVolume);
        end
        function dJ = createZeroGradients(obj,n)
            dJ = cell(n,1);
            for i = 1:n
                dJ{i} = copy(obj.baseFun);
                dJ{i}.setFValues(zeros(size(obj.baseFun.fValues)));
            end
        end
    end
    methods (Static, Access = public)
        function title = getTitleToPlot()
            title = 'Volume';
        end
    end
end