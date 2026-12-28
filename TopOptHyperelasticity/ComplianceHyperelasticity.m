classdef ComplianceHyperelasticity < handle

    properties (Access = private)
        quadrature
    end

    properties (Access = private)
        mesh
        stateProblem
    end

    methods (Access = public)
        function obj = ComplianceHyperelasticity(cParams)
            obj.init(cParams);
            obj.createQuadrature();
        end

        function [J,dJ] = computeFunctionAndGradient(obj,mat,dMat)
            uS = obj.computeStateVariable(mat);
            f  = obj.stateProblem.computeExternalForces();
            uA = obj.stateProblem.solveAdjoint(f);
            J  = obj.computeFunctionValue(f,uS);
            dJ = obj.computeGradient(dMat,uS,uA);
        end
    end

    methods (Access = private)
        function init(obj,cParams)
            obj.mesh         = cParams.mesh;
            obj.stateProblem = cParams.stateProblem;
        end

        function createQuadrature(obj)
            quad = Quadrature.create(obj.mesh,2);
            obj.quadrature = quad;
        end

        function uS = computeStateVariable(obj,mat)
            obj.stateProblem.updateMaterial(mat);
            obj.stateProblem.solve();
            uS = obj.stateProblem.uFun;
        end

        function uA = computeAdjointVariable(obj,mat)
            obj.adjointProblem.updateMaterial(mat);
            obj.adjointProblem.solve();
            uA = obj.adjointProblem.uFun;
        end

        function J = computeFunctionValue(~,f,uS) % Compliance
            J = f'*reshape(uS.fValues',[uS.nDofs 1]);    % J = f·u
        end
    end

    methods (Static, Access = private)
        function dJ = computeGradient(dMat,uS,uA)
            F     = Identity(uS) + Grad(uS)';
            invFt = Inv(F');
            jac   = Det(F);
            dJ    = cell(length(dMat),1);
            for i = 1:length(dMat)
                dP    = dMat{i}.mu.*(F-invFt) + dMat{i}.lambda.*log(jac).*invFt;
                dJ{i} = DDP(Grad(uA)',dP);
            end
        end
    end
end

