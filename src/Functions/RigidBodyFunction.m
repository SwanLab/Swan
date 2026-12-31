classdef RigidBodyFunction < BaseFunction

    properties (Access = public)
%                  ndimf
        nbasis
        basisFunctions
    end

    properties (GetAccess = public, SetAccess = private)
        fValues   % one coefficient per rigid body mode
        nDofs
        nDofsElem
    end

    properties (Access = private)
        basisGradients
        refPoint
        %         mesh

        fun

    end

    properties (Access = private)

    end

    methods (Access = public)

        function obj = RigidBodyFunction(cParams)
            obj.init(cParams)
            obj.computeBasisFunctions();
            obj.computeBasisGradients();
        end

        function setFValues(obj,fV)
            obj.fValues = fV;
            obj.fxVOld  = [];
        end

        function gradF = computeGrad(obj,xV) % ndim x ndimf, as in LagrangianFunction
            gradF = 0;
            for i = 1:obj.nbasis
                gradI = pagetranspose(obj.evaluateBasisGrad(i,xV));
                gradF = gradF + obj.fValues(i)*gradI;
            end
        end

        function c = getDofConnec(obj) % Modes are global: every element sees all of them
            c = repmat(1:obj.nbasis,[obj.mesh.nelem 1]);
        end

        function phiI = evaluateBasis(obj,iDof,xV)
            phiI = obj.basisFunctions{iDof}.evaluate(xV);
        end

        function gradI = evaluateBasisGrad(obj,iDof,xV) % ndimf x ndim
            gradI = repmat(obj.basisGradients{iDof},[1 1 size(xV,2) obj.mesh.nelem]);
        end

%         function fxV = evaluateNew(obj, xGLoc)
%             phiU = obj.basisFunctions{1}.evaluate(xGLoc);
%             phiV = obj.basisFunctions{2}.evaluate(xGLoc);
%             phiT = obj.basisFunctions{3}.evaluate(xGLoc);
%             u     = obj.fValues(1);
%             v     = obj.fValues(2);
%             theta = obj.fValues(3);
%             fxV = u*phiU + v*phiV + theta*phiT;
%         end

        function bE = evaluateBasisFunctions(obj,xGloc)
            for i=1:obj.nbasis
                bE{i} = obj.basisFunctions{i}.evaluate(xGloc);
            end
        end

        function R = projectBasisFunctions(obj,interp)
            for i = 1:obj.nbasis
                R{i} = obj.basisFunctions{i}.project(interp);
            end
        end

        function plot(obj)
            p1DiscFun = obj.project('P1D');
            p1DiscFun.plot();
        end

         function [RB,dofs] = restrictToBoundary(obj,bMesh)
%              nodes      = unique(bMesh.globalConnec(:));
             mesh       = bMesh.mesh;
             RB   = RigidBodyFunction.create(mesh,obj.refPoint);
             RB.setFValues(obj.fValues);
             dofs = 1:obj.nbasis; % Modes are global: the same on every boundary
%              s.fValues = zeros(obj.nbasis,1);
%              s.ndimf    = obj.ndimf;  
%              s.refPoint = obj.refPoint;
% %              functionType = obj.functionType;
%              for i=1:obj.nbasis
%                  basis{i} = obj.basisFunctions{i}.fValues(nodes,:);                 
%              end
%              RB = RigidBodyFunction.create(bMesh.mesh,basis,obj.functionType);
         end
         
    end

    methods (Access = public, Static)

        function RB = create(mesh,refPoint)
            s.ndimf    = mesh.ndim;
            nModes     = mesh.ndim*(mesh.ndim+1)/2;
            s.fValues  = zeros(nModes,1);
            s.mesh     = mesh;
            s.refPoint = refPoint;
            RB = RigidBodyFunction(s);
        end

        function fS = times(f1,f2)
            fS = f1.fValues.*f2.fValues;
            s.fValues = fS;
            s.mesh    = f1.mesh;
            fS = RigidBodyFunction(s);
        end

        function fS = sum(f1,f2)
            fS = f1.fValues+f2.fValues;
            s.fValues = fS;
            s.mesh    = f1.mesh;
            fS = RigidBodyFunction(s);
        end

    end

    methods (Access = private)

        function init(obj,cParams)
            obj.fValues  = cParams.fValues;
            obj.refPoint = cParams.refPoint;
            obj.mesh     = cParams.mesh;
            obj.ndimf    = cParams.ndimf;
        end

        function computeBasisFunctions(obj)
            switch obj.mesh.ndim
                case 2
                    obj.basisFunctions{1} = obj.computeXTranslationBase2D();
                    obj.basisFunctions{2} = obj.computeYTranslationBase2D();
                    obj.basisFunctions{3} = obj.computeRotationBase2D();
                case 3
                    obj.basisFunctions{1} = obj.computeXTranslationBase3D();
                    obj.basisFunctions{2} = obj.computeYTranslationBase3D();
                    obj.basisFunctions{3} = obj.computeZTranslationBase3D();
                    obj.basisFunctions{4} = obj.computeXRotationBase3D();
                    obj.basisFunctions{5} = obj.computeYRotationBase3D();
                    obj.basisFunctions{6} = obj.computeZRotationBase3D();
            end
            obj.nbasis    = length(obj.basisFunctions);
            obj.nDofs     = obj.nbasis;
            obj.nDofsElem = obj.nbasis;
        end

        function computeBasisGradients(obj)
            % G(i,j) = du_i/dx_j: zero for translations, skew-symmetric and
            % constant for rotations. Same order as the basis functions.
            nDim = obj.mesh.ndim;
            G    = repmat({zeros(nDim)},[1 obj.nbasis]);
            switch nDim
                case 2
                    G{3} = [0 -1; 1 0];
                case 3
                    G{4} = [0 0 0; 0 0 -1; 0 1 0];
                    G{5} = [0 0 1; 0 0 0; -1 0 0];
                    G{6} = [0 -1 0; 1 0 0; 0 0 0];
            end
            obj.basisGradients = G;
        end

        function f = computeXTranslationBase2D(obj)
            f = ConstantFunction.create([1;0],obj.mesh);
        end

        function f = computeYTranslationBase2D(obj)
            f = ConstantFunction.create([0;1],obj.mesh);
        end

        function f = computeRotationBase2D(obj)
            x0 = obj.refPoint(1);
            y0 = obj.refPoint(2);
            s.fHandle = @(x) [-(x(2,:,:)-y0);x(1,:,:)-x0];
            s.ndimf   = obj.ndimf;
            s.mesh    = obj.mesh;
            f= AnalyticalFunction(s);
        end

        function f = computeXTranslationBase3D(obj)
            f = ConstantFunction.create([1;0;0],obj.mesh);
        end

        function f = computeYTranslationBase3D(obj)
            f = ConstantFunction.create([0;1;0],obj.mesh);
        end

        function f = computeZTranslationBase3D(obj)
            f = ConstantFunction.create([0;0;1],obj.mesh);
        end

        function f = computeXRotationBase3D(obj)
            y0 = obj.refPoint(2);
            z0 = obj.refPoint(3);
            s.fHandle = @(x) [zeros(size(x(1,:,:)));-(x(3,:,:)-z0);x(2,:,:)-y0];
            s.ndimf   = obj.ndimf;
            s.mesh    = obj.mesh;
            f= AnalyticalFunction(s);
        end

        function f = computeYRotationBase3D(obj)
            x0 = obj.refPoint(1);
            z0 = obj.refPoint(3);
            s.fHandle = @(x) [x(3,:,:)-z0;zeros(size(x(1,:,:)));-(x(1,:,:)-x0)];
            s.ndimf   = obj.ndimf;
            s.mesh    = obj.mesh;
            f= AnalyticalFunction(s);
        end

        function f = computeZRotationBase3D(obj)
            x0 = obj.refPoint(1);
            y0 = obj.refPoint(2);
            s.fHandle = @(x) [-(x(2,:,:)-y0);x(1,:,:)-x0;zeros(size(x(1,:,:)))];
            s.ndimf   = obj.ndimf;
            s.mesh    = obj.mesh;
            f= AnalyticalFunction(s);
        end

    end

    methods(Access=protected)

        function fxV = evaluateNew(obj, xGLoc)
            switch obj.mesh.ndim
                case 2
                    phiU = obj.basisFunctions{1}.evaluate(xGLoc);
                    phiV = obj.basisFunctions{2}.evaluate(xGLoc);
                    phiT = obj.basisFunctions{3}.evaluate(xGLoc);
                    u     = obj.fValues(1);
                    v     = obj.fValues(2);
                    theta = obj.fValues(3);
                    fxV = u*phiU + v*phiV + theta*phiT;
                case 3
                    phiU  = obj.basisFunctions{1}.evaluate(xGLoc);
                    phiV  = obj.basisFunctions{2}.evaluate(xGLoc);
                    phiW  = obj.basisFunctions{3}.evaluate(xGLoc);
                    phiTx = obj.basisFunctions{4}.evaluate(xGLoc);
                    phiTy = obj.basisFunctions{5}.evaluate(xGLoc);
                    phiTz = obj.basisFunctions{6}.evaluate(xGLoc);
                    u      = obj.fValues(1);
                    v      = obj.fValues(2);
                    w      = obj.fValues(3);
                    thetaX = obj.fValues(4);
                    thetaY = obj.fValues(5);
                    thetaZ = obj.fValues(6);
                    fxV = u*phiU + v*phiV + w*phiW...
                          + thetaX*phiTx + thetaY*phiTy + thetaZ*phiTz;
            end
        end

    end

end