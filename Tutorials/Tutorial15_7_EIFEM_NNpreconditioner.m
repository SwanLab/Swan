classdef Tutorial15_7_EIFEM_NNpreconditioner < handle

    properties (GetAccess = public, SetAccess = private)
        EIFEoper      % T(mu) and Kcoarse(mu), networks trained in Tutorial15_5
        solEIFEM      
        solILU      
        solCG       
    end

    properties (Access = private)
        fileNameEIFEM
        r
        ndim
        nelem
        bounds
        referenceMesh
        nSubdomains
        tolResidual
        tolSameNode
        mesh
        designVariable
        boundaryConditions
        bcApplier
    end

    methods (Access = public)

        function obj = Tutorial15_7_EIFEM_NNpreconditioner()
            close all
            obj.init();
            obj.createReferenceMesh();
            obj.createOperators();
            obj.solveElasticProblem();
            obj.plotSolution();
        end

    end

    methods (Access = private)

        function init(obj)
            obj.fileNameEIFEM = fullfile('Tutorials','OfflineResults','NN','parametrizedEIFEM_NN.mat');
            obj.r             = [0.25 0.40 0.55 0.20 0.45 0.60;
                                 0.50 0.20 0.35 0.60 0.25 0.40;
                                 0.35 0.55 0.45 0.30 0.50 0.25];
            obj.nSubdomains   = size(obj.r');      % nx ny
            obj.tolResidual   = 1e-8;
            obj.tolSameNode   = 1e-10;
            obj.ndim          = 2;
            obj.nelem         = [20 20];
            obj.bounds        = [2 2];
        end

        function createReferenceMesh(obj)
            m.meshSource      = 'Generated';
            m.ndim            = obj.ndim;
            m.nelem           = obj.nelem;
            m.bounds          = obj.bounds;
            obj.referenceMesh = ReferenceCellMesh(m).create();
        end

        function createOperators(obj)
            d                    = load(obj.fileNameEIFEM,'EIFEoper');
            E                    = d.EIFEoper;
            obj.EIFEoper.T       = @(mu) E.T(mu,obj.referenceMesh);
            obj.EIFEoper.Kcoarse = E.Kcoarse;
        end

        %% Elastic problem

        function solveElasticProblem(obj)
            bS                              = obj.referenceMesh.createBoundaryMesh();
            [obj.mesh,~,iC,lG,iCR,discMesh] = obj.createMeshDomain();
            [obj.boundaryConditions,dir]    = obj.createBoundaryConditions();
            obj.bcApplier                   = obj.createBCapplier();
            [LHSr,RHSr]                     = obj.createElasticProblem();
            Pmult                           = obj.createPreconditioner(dir,iC,lG,bS,iCR,discMesh,LHSr);
            Milu                            = obj.createILUpreconditioner(LHSr);
            xSol                            = LHSr\RHSr;         

            obj.solEIFEM = obj.solvePCG(Pmult,LHSr,RHSr,xSol);
            obj.solILU   = obj.solvePCG(Milu,LHSr,RHSr,xSol);
            obj.solCG    = obj.solvePCG(obj.createIdentityPreconditioner(),LHSr,RHSr,xSol);
        end

        function s = solvePCG(obj,P,LHS,RHS,xSol)
            solver = obj.createSolver(P,zeros(size(RHS)),obj.tolResidual);
            [~,s.residual,s.error,s.errAnorm] = solver.solve(LHS,RHS,xSol);
        end

        function [mD,mSb,iC,lG,iCR,discMesh] = createMeshDomain(obj)
            s.nsubdomains   = obj.nSubdomains;
            s.meshReference = obj.referenceMesh;
            s.tolSameNode   = obj.tolSameNode;
            m = MeshCreatorFromRVE.create(s);
            [mD,mSb,iC,~,lG,iCR,discMesh] = m.create();
        end

        function [bC,Dir] = createBoundaryConditions(obj)
            minx = min(obj.mesh.coord(:,1));  maxx = max(obj.mesh.coord(:,1));
            tolBound = obj.tolSameNode;
            isLeft   = @(coor) (abs(coor(:,1) - minx) < tolBound);
            isRight  = @(coor) (abs(coor(:,1) - maxx) < tolBound);

            Dir{1}.domain    = @(coor) isLeft(coor);
            Dir{1}.direction = [1,2];
            Dir{1}.value     = 0;

            dirichletFun = [];

            for i = 1:numel(Dir)
                dir = DirichletCondition(obj.mesh, Dir{i});
                dirichletFun = [dirichletFun, dir];
            end

            PL.domain    = @(coor) isRight(coor);    
            PL.direction = 1;
            PL.value     = 1;
            pointload    = TractionLoad(obj.mesh,PL,'DIRAC');

            s.pointloadFun = pointload;
            s.dirichletFun = dirichletFun;
            s.periodicFun  = [];
            s.mesh         = obj.mesh;
            bC             = BoundaryConditions(s);
        end

        function bcApplier = createBCapplier(obj)
            s.mesh               = obj.mesh;
            s.boundaryConditions = obj.boundaryConditions;
            bcApplier            = BCApplier(s);
        end

        function [LHSr,RHSr] = createElasticProblem(obj)
            u          = LagrangianFunction.create(obj.mesh,obj.mesh.ndim,'P1');
            material   = obj.createMaterial();
            [lhs,LHSr] = obj.computeStiffnessMatrix(u,material);
            RHSr       = obj.computeForces(lhs,u);
        end

        %% Material (as in the TFG)

        function material = createMaterial(obj)
            obj.createDesignVariable();
            C        = obj.createMaterialInterpolator();
            material = C(obj.designVariable.fun);
        end

        function createDesignVariable(obj)
            ls = obj.computeLevelSet();
            sUm.backgroundMesh = obj.mesh;
            sUm.boundaryMesh   = obj.mesh.createBoundaryMesh();
            uMesh              = UnfittedMesh(sUm);
            uMesh.compute(-ls);              

            funLS        = CharacteristicFunction.create(uMesh);
            s.filterType = 'LUMP';
            s.mesh       = obj.mesh;
            s.trial      = LagrangianFunction.create(obj.mesh,1,'P1');
            f            = Filter.create(s);
            s.fun        = f.compute(funLS,2);
            s.type       = 'Density';
            s.plotting   = false;
            obj.designVariable = DesignVariable.create(s);
        end

        function ls = computeLevelSet(obj)
            % One circle per cell, with its own radius and center
            [x0,y0] = obj.computeSubdomainCentroid();
            [Nx,Ny] = size(obj.r);
            GeomParams(Nx,Ny) = struct('type',[],'radius',[],'xCoorCenter',[],'yCoorCenter',[]);
            for i = 1:Nx
                for j = 1:Ny
                    GeomParams(i,j).type        = 'Circle';
                    GeomParams(i,j).radius      = obj.r(i,j);
                    GeomParams(i,j).xCoorCenter = x0(i,j);
                    GeomParams(i,j).yCoorCenter = y0(i,j);
                end
            end
            s.type       = 'GivenPattern';
            s.paramsList = GeomParams;
            g            = GeometricalFunction(s);
            phiFun       = g.computeLevelSetFunction(obj.mesh);
            ls           = phiFun.fValues;
        end

        function [x0,y0] = computeSubdomainCentroid(obj)
            xMin = min(obj.mesh.coord(:,1));
            xMax = max(obj.mesh.coord(:,1));
            yMin = min(obj.mesh.coord(:,2));
            yMax = max(obj.mesh.coord(:,2));

            dx = max(obj.referenceMesh.coord(:,1)) - min(obj.referenceMesh.coord(:,1));
            dy = max(obj.referenceMesh.coord(:,2)) - min(obj.referenceMesh.coord(:,2));

            xCenter = xMin + dx/2 : dx : xMax - dx/4;
            yCenter = yMin + dy/2 : dy : yMax - dy/4;

            [x0,y0] = meshgrid(xCenter,yCenter);
        end

        function C = createMaterialInterpolator(obj)
            E0  = 1e-3;
            nu0 = 1/3;
            E1  = 1;
            nu1 = 1/3;
            N   = obj.mesh.ndim;

            computeMu    = @(E,nu) E/(2*(1+nu));
            computeKappa = @(E,nu) E/(N*(1-(N-1)*nu));
            muA    = computeMu(E0,nu0);
            kappaA = computeKappa(E0,nu0);
            muB    = computeMu(E1,nu1);
            kappaB = computeKappa(E1,nu1);

            mu     = @(rho) Expand(SimpAllInterpolator.computeMu(muA,muB,kappaA,kappaB,rho,N),4);
            kappa  = @(rho) Expand(SimpAllInterpolator.computeKappa(muA,muB,kappaA,kappaB,rho,N),4);
            lambda = @(rho) kappa(rho) - (2/N)*mu(rho);
            I      = ConstantFunction.create(eye4D(N),obj.mesh);
            IxI    = ConstantFunction.create(kronEye(N),obj.mesh);
            C      = @(rho) 2*mu(rho).*I + lambda(rho).*IxI;
        end

        %% Stiffness matrix and forces

        function [LHS,LHSr] = computeStiffnessMatrix(obj,u,C)
            LHS  = IntegrateLHS(@(u,v) DDP(SymGrad(v),DDP(C,SymGrad(u))),u,u,obj.mesh,'Domain',2);
            LHSr = obj.bcApplier.fullToReducedMatrixDirichlet(LHS);
        end

        function RHS = computeForces(obj,stiffness,u)
            bc  = obj.boundaryConditions;
            t   = bc.tractionFun;
            rhs = zeros(u.nDofs,1);
            for i = 1:numel(t)
                rhs = rhs + t(i).computeRHS(u);
            end
            dirich  = bc.dirichlet_dofs;
            dirichV = bc.dirichlet_vals;
            if ~isempty(dirich)
                rhs = rhs - stiffness(:,dirich)*dirichV;
            end
            RHS = obj.bcApplier.fullToReducedVectorDirichlet(rhs);
        end

        %% Preconditioner and solver

        function Mmult = createPreconditioner(obj,dir,iC,lG,bS,iCR,discMesh,LHSr)
            Meifem = obj.createEIFEMPreconditioner(dir,iC,lG,bS,iCR,discMesh);
            Milu   = obj.createILUpreconditioner(LHSr);
            Mmult  = obj.createMultiplicativePreconditioner(Milu,Meifem,Milu);
        end

        function Meifem = createEIFEMPreconditioner(obj,dir,iC,lG,bS,iCR,dMesh)
            ss.ddDofManager = obj.createDomainDecompositionDofManager(iC,lG,bS,iCR);
            ss.EIFEMsolver  = obj.createEIFEM(dir,dMesh);
            ss.bcApplier    = obj.bcApplier;
            ss.dMesh        = dMesh;
            ss.type         = 'EIFEM';
            Meifem          = Preconditioner.create(ss);
        end

        function eifem = createEIFEM(obj,dir,dMesh)
            s.RVE     = TrainedRVE(obj.EIFEoper);
            s.mesh    = obj.createCoarseMesh();
            s.DirCond = dir;
            s.mu      = obj.createParameterField(s.mesh);
            s.meshRef = dMesh;
            eifem     = EIFEMnonPeriodic(s);
        end

        function mu = createParameterField(obj,mCoarse)
            s.mesh    = mCoarse;
            s.ndimf   = 1;
            s.order   = 'P0';
            s.fValues = reshape(obj.r.',[],1);
            mu.fun    = LagrangianFunction(s);
        end

        function mCoarse = createCoarseMesh(obj)
            s.nsubdomains   = obj.nSubdomains;
            s.meshReference = obj.createReferenceCoarseMesh();
            s.tolSameNode   = obj.tolSameNode;
            mRVECoarse      = MeshCreatorFromRVE.create(s);
            [mCoarse,~,~]   = mRVECoarse.create();
        end

        function cMesh = createReferenceCoarseMesh(obj)
            x = obj.referenceMesh.coord;
            xmin = min(x(:,1)); xmax = max(x(:,1));
            ymin = min(x(:,2)); ymax = max(x(:,2));
            s.coord  = [xmin ymin; xmax ymin; xmax ymax; xmin ymax];
            s.connec = [1 2 3 4];
            cMesh    = Mesh.create(s);
        end

        function d = createDomainDecompositionDofManager(obj,iC,lG,bS,iCR)
            s.nSubdomains             = obj.nSubdomains;
            s.interfaceConnec         = iC;
            s.interfaceConnecReshaped = iCR;
            s.locGlobConnec           = lG;
            s.nBoundaryNodes          = bS{1}.mesh.nnodes;
            s.nReferenceNodes         = obj.referenceMesh.nnodes;
            s.nNodes                  = obj.mesh.nnodes;
            s.nDimf                   = obj.mesh.ndim;
            d = DomainDecompositionDofManager(s);
        end

        function Milu = createILUpreconditioner(~,LHS)
            s.LHS  = LHS;
            s.type = 'ILU';
            Milu   = Preconditioner.create(s);
        end

        function M = createMultiplicativePreconditioner(~,varargin)
            s.varargin = varargin;
            s.type     = 'Multiplicative';
            M          = Preconditioner.create(s);
        end

        function M = createIdentityPreconditioner(~)
            M.apply  = @(~,r) r;
            M.update = @() [];
        end

        function solver = createSolver(~,P,x0,tol)
            s.x0             = x0;
            s.preconditioner = P;
            s.tol            = tol;
            solver           = PCG(s);
        end

        %% Results

        function plotSolution(obj)
            figure('Position',[65 280 1800 600])
            tiledlayout(1,3)
            obj.plotComparison('residual','Residual','Residual')
            obj.plotComparison('error','||error||_{L2}','Error')
            obj.plotComparison('errAnorm','Energy norm','Error in energy norm')
        end

        function plotComparison(obj,name,yName,titleName)
            nexttile
            plot(obj.solEIFEM.(name),'linewidth',2)
            hold on
            plot(obj.solILU.(name),'linewidth',2)
            plot(obj.solCG.(name),'linewidth',2)
            set(gca,'XScale','log','YScale','log')
            xlabel('Iteration')
            ylabel(yName)
            title(titleName)
            legend({'PCG + ILU-EIFEM(NN)-ILU','PCG + ILU','CG'},'Location','southoutside')
        end

    end

end
