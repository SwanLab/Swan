classdef Test < BaseFunction
    
    properties (Access = public)
          %      mesh
          %  ndimf
    end
    
    properties (Access = private)
        
    end
    
    properties (Access = private)
        uFun
        iDof
    end
    
    methods (Access = public)
        
        function obj = Test(uFun,i)
            obj.uFun = uFun;
            obj.mesh = uFun.mesh;
            obj.ndimf = uFun.ndimf;
            obj.iDof = i; 
        end
        
        function gradN = computeGrad(obj,xV)
            gradN = obj.uFun.evaluateBasisGrad(obj.iDof,xV);
        end

        function test = updateMesh(obj,m)
            uF   = LagrangianFunction.create(m,obj.ndimf,obj.uFun.order);
            test = Test(uF,obj.iDof);
        end

    end

    methods (Access = protected)

        function Ni = evaluateNew(obj,xV)
            Ni = obj.uFun.evaluateBasis(obj.iDof,xV);
        end

    end


end