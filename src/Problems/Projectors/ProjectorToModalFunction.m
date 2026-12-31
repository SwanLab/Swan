classdef ProjectorToModalFunction < Projector

    properties (Access = private)
        mesh
        basis
        functionType
    end

    methods (Access = public)

        function obj = ProjectorToModalFunction(cParams)
            obj.mesh = cParams.mesh;
            obj.basis = cParams.basis;
            obj.functionType = cParams.functionType;
        end

        function xFun = project(obj, x)
            LHS = obj.computeLHS();
            RHS = obj.computeRHS(x);
            xProj = full(LHS\RHS);
            s.mesh    = obj.mesh;
            s.fValues = xProj;
            s.basis = obj.basis;
            s.functionType = obj.functionType;
            xFun = ModalFunction(s);
        end

    end

    methods (Access = private)

        function LHS = computeLHS(obj)
            test  = ModalFunction.create(obj.mesh,obj.basis,obj.functionType);
            trial = ModalFunction.create(obj.mesh,obj.basis,obj.functionType);
            f = @(u,v) DP(v,u);
            LHS = IntegrateLHS(f,test,trial,obj.mesh,'Domain',2);
        end

        function RHS = computeRHS(obj,fun)
            test  = ModalFunction.create(obj.mesh,obj.basis,obj.functionType);
            f    = @(v) DP(fun,v);
            RHS  = IntegrateRHS(f,test,obj.mesh,'Domain',2);
        end

        function q = createRHSQuadrature(obj, fun)
            ord = obj.determineQuadratureOrder(fun);
            q = Quadrature.set(obj.mesh.type);
            q.computeQuadrature(ord);
        end

    end

end