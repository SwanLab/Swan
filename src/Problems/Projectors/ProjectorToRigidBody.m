classdef ProjectorToRigidBody < Projector

    properties (Access = private)
        mesh
        refPoint
    end

    methods (Access = public)

        function obj = ProjectorToRigidBody(cParams)
            obj.mesh     = cParams.mesh;
            obj.refPoint = cParams.refPoint;
        end

        function xFun = project(obj, x)
            LHS = obj.computeLHS();
            RHS = obj.computeRHS(x);
            xProj = full(LHS\RHS);
            s.mesh     = obj.mesh;
            s.fValues  = xProj;
            s.refPoint = obj.refPoint;
            s.ndimf    = x.ndimf;
            xFun = RigidBodyFunction(s);
        end

    end

    methods (Access = private)

        function LHS = computeLHS(obj)
            test  = RigidBodyFunction.create(obj.mesh,obj.refPoint);
            trial = RigidBodyFunction.create(obj.mesh,obj.refPoint);
            f   = @(u,v) DP(v,u);
            LHS = IntegrateLHS(f,test,trial,obj.mesh,'Domain',3);
        end

        function RHS = computeRHS(obj,fun)
            test = RigidBodyFunction.create(obj.mesh,obj.refPoint);
            f    = @(v) DP(fun,v);
            RHS  = IntegrateRHS(f,test,obj.mesh,'Domain',3);
        end

        function q = createRHSQuadrature(obj, fun)
            ord = obj.determineQuadratureOrder(fun);
            q = Quadrature.create(fun.mesh,ord);
%             q.computeQuadrature(ord);
        end

    end

end
