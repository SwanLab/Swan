classdef EIFEMnonPeriodic < handle
    % EIFEM coarse solver with a different (parametrized) cell per coarse
    % element. The cell operators come from a TrainedRVE built from an
    % EIFEMParametrization result, whose handles take the parameters as
    % mu = [nPts x nParam] (one row per coarse element):
    %   RVE.Kcoarse(mu)  -> [nDofC x nDofC x nPts]
    %   RVE.dKcoarse(mu) -> [nDofC x nDofC x nParam x nPts]
    %   RVE.T(mu)        -> [nDofF x nDofC x nPts]   (else RVE.Tdef + RVE.Trb)
    %
    % The coarse DOF order of each element follows the training (see
    % CoarseFunctions), so the coarse mesh connectivity must list the cell
    % corners in that order.
    %
    %   s.mesh    = coarseMesh;   s.RVE = TrainedRVE(EIFEoper or file);
    %   s.mu      = designVariable;   % s.mu.fun.fValues = [nElem x nParam]
    %   s.DirCond = sDir;   s.meshRef = discMesh;
    %   eifem     = EIFEMnonPeriodic(s);

    properties (GetAccess = public, SetAccess = private)
        Fcoarse
    end

    properties (Access = private)
        RVE
        mesh
        DirCond
        meshRef
        mu
        Fext
    end

    properties (Access = private)
        LHS
        Kel
        U
        boundaryConditions
        bcApplier
        dispFun
    end

    methods (Access = public)

        function obj = EIFEMnonPeriodic(cParams)
            obj.init(cParams)
            obj.computeLHS(obj.mu);
            obj.computeDownscaling(obj.mu);
            obj.createBoundaryConditions();
            ss.mesh               = obj.mesh;
            ss.boundaryConditions = obj.boundaryConditions;
            obj.bcApplier         = BCApplier(ss);
        end

        function [u,uCoarse] = apply(obj,r)
            obj.Fext    = r;
            [u,uCoarse] = obj.solve(obj.Fext);
        end

        function [u,uCoarse] = solve(obj,Ffine)
            % Projects the given fine force every call (preconditioner use:
            % Ffine is the current residual).
            FcoarseD = obj.projectExternalForce(Ffine);
            RHS      = obj.assembleRHSvector(FcoarseD);
            uCoarse  = obj.solveCoarseSystem(RHS);
            u        = obj.reconstructSolution(uCoarse);
        end

        function uCoarse = coarseSolve(obj,Ffine)
            % Optimization use: the coarse force is projected once, with the
            % downscaling of the initial design, and then kept (as in the
            % original code).
            if isempty(obj.Fcoarse)
                FcoarseD    = obj.projectExternalForce(Ffine);
                obj.Fcoarse = obj.assembleRHSvector(FcoarseD);
            end
            uCoarse = obj.solveCoarseSystem(obj.Fcoarse);
        end

        function updateDownscaling(obj,mu)
            obj.computeDownscaling(mu);
        end

        function computeLHS(obj,mu)
            obj.computeElementalLHS(mu);
            obj.LHS = obj.assembleMatrix(obj.Kel,obj.dispFun,obj.dispFun);
        end

        function dK = computeGradK(obj,mu)
            dK = obj.RVE.dKcoarse(mu.fValues);
        end

        function uL = global2local(obj,uG)
            dofConec = obj.dispFun.getDofConnec();
            uL       = reshape(uG(dofConec), size(dofConec)).';   % [nDofsElem x nElem]
        end

    end

    methods (Access = private)

        function init(obj,cParams)
            obj.mesh    = cParams.mesh;
            obj.meshRef = cParams.meshRef;
            obj.RVE     = cParams.RVE;
            obj.DirCond = cParams.DirCond;
            obj.dispFun = LagrangianFunction.create(obj.mesh, obj.mesh.ndim,'P1');
            obj.mu      = cParams.mu.fun;
            if isfield(cParams,'Fext')
                obj.Fext = cParams.Fext;
            end
        end

        function uCoarse = solveCoarseSystem(obj,RHS)
            LHSred  = obj.bcApplier.fullToReducedMatrixDirichlet(obj.LHS);
            RHSred  = obj.bcApplier.fullToReducedVectorDirichlet(RHS);
            LHSred  = (LHSred + LHSred.')/2;
            uRed    = LHSred\RHSred;
            uCoarse = obj.bcApplier.reducedToFullVectorDirichlet(uRed);
        end

        function computeElementalLHS(obj,mu)
            ndof    = obj.dispFun.nDofsElem;
            obj.Kel = reshape(obj.RVE.Kcoarse(mu.fValues),[ndof ndof size(mu.fValues,1)]);
        end

        function computeDownscaling(obj,mu)
            if ~isempty(obj.RVE.T)
                obj.U = obj.RVE.T(mu.fValues);
            else
                obj.U = obj.RVE.Tdef(mu.fValues) + obj.RVE.Trb(mu.fValues);
            end
        end

        function A = assembleMatrix(~,Aelem,f1,f2)
            dofsF1 = f1.getDofConnec();
            if isequal(f1, f2)
                dofsF2 = dofsF1;
            else
                dofsF2 = f2.getDofConnec();
            end
            nDofs1     = numel(f1.fValues);
            nDofs2     = numel(f2.fValues);
            ndofsElem1 = size(Aelem, 1);
            ndofsElem2 = size(Aelem, 2);

            [iElem, jElem] = meshgrid(1:ndofsElem1, 1:ndofsElem2);
            iElem = iElem(:);
            jElem = jElem(:);

            dofsI = dofsF1(:, iElem);
            dofsJ = dofsF2(:, jElem);

            rowIdx = dofsI(:);
            colIdx = dofsJ(:);
            Aval   = permute(Aelem,[3 2 1]);
            values = Aval(:);
            A = sparse(rowIdx, colIdx, values, nDofs1, nDofs2);
        end

        function RHS = assembleRHSvector(obj,F)
            Fcoarse = reshape(F,1,obj.dispFun.nDofsElem,[]);
            Fcoarse = squeeze(Fcoarse);
            RHS     = obj.assembleVector(Fcoarse,obj.dispFun);
        end

        function F = assembleVector(~,Felem,f)
            dofConnec = f.getDofConnec();
            nDofs     = numel(f.fValues);
            rowIdx    = dofConnec(:);
            Felem     = Felem';
            F = sparse(rowIdx, 1, Felem(:), nDofs, 1);
        end

        function createBoundaryConditions(obj)
            dirichletFun = [];
            for i = 1:numel(obj.DirCond)
                dir = DirichletCondition(obj.mesh, obj.DirCond{i});
                dirichletFun = [dirichletFun, dir]; %#ok<AGROW>
            end
            s.pointloadFun = [];
            s.dirichletFun = dirichletFun;
            s.periodicFun  = [];
            s.mesh         = obj.mesh;
            obj.boundaryConditions = BoundaryConditions(s);
        end

        function Fcoarse = projectExternalForce(obj,Ffine)
            % Fcoarse(:,e) = U(:,:,e)' * Ffine(:,e)
            Fpage   = reshape(Ffine, size(Ffine,1), 1, []);
            Fcoarse = pagemtimes(obj.U, 'ctranspose', Fpage, 'none');
            Fcoarse = reshape(Fcoarse, size(obj.U,2), []);
        end

        function u = reconstructSolution(obj,uCoarse)
            % u(:,e) = U(:,:,e) * uCoarse(dofs of e)
            dofConec = obj.dispFun.getDofConnec();
            uCelem   = reshape(uCoarse(dofConec), size(dofConec)).';
            uCpage   = reshape(uCelem, size(uCelem,1), 1, []);
            u        = pagemtimes(obj.U, uCpage);
            u        = reshape(u, size(obj.U,1), []);
        end

    end

end
