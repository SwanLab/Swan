classdef Tutorial14_5_EIFEMparametricPreconditioner < handle
    % Parametric EIFEM preconditioner on a domain made of framed X-lattice
    % cells (meshLattice2paramConforming) with a different (tFrame, h) in
    % each cell.
    %
    % Offline: the cell is trained on tFrame, h in 0.06:0.025:0.4 (i.e. up
    % to 0.385) and the operators are fitted with EIFEMParametrization
    % (degree 8). The result is loaded from obj.fileNameEIFEM. To
    % regenerate it:
    %     t.meshGenerator = @meshLattice2paramConforming;
    %     s.data         = LatticeTraining2param(t).compute();
    %     s.interpolator = struct('type','Polynomial','degree',8);
    %     s.outputFile   = obj.fileNameEIFEM;
    %     EIFEMParametrization(s).compute();
    %
    % Online: the elastic problem is solved with CG preconditioned by
    % ILU-EIFEM-ILU.

    properties (Access = private)
        referenceMesh
        mesh
        boundaryConditions
        bcApplier
        fileNameEIFEM
        tolSameNode
        solverType
        young
        poisson
        tolResidual
        nSubdomains
    end

    properties (Access = private)
        mu          % [nElem x 2] = [tFrame, h], row-major element order
        muMin
        muMax
        xmin
        xmax
        ymin
        ymax
        Nr
        Ntheta
    end

    methods (Access = public)

        function obj = Tutorial14_5_EIFEMparametricPreconditioner()
            close all
            obj.init()

            [obj.mesh,iC,lG,iCR,discMesh,bS] = obj.createMesh();
            [obj.boundaryConditions,dir]     = obj.createBoundaryConditions();
            obj.bcApplier                    = obj.createBCapplier();
            [LHSr,RHSr]                      = obj.createElasticProblem();
            Pmult                            = obj.createPreconditioner(dir,iC,lG,bS,iCR,discMesh,LHSr);
            pcg                              = obj.createSolver(Pmult,zeros(size(RHSr)),obj.tolResidual);
            cg                               = obj.createSolver(obj.createIdentityPreconditioner(),zeros(size(RHSr)),obj.tolResidual);
            [uPCG,residualPCG,~,~]           = pcg.solve(LHSr,RHSr);
            [uCG,residualCG,~,~]             = cg.solve(LHSr,RHSr);
            obj.plotResidual(residualPCG,residualCG)

            % Comparison with plain CG and the direct solution:
            % xSol = LHSr\RHSr;
            % pcg  = obj.createSolver(Pmult,zeros(size(RHSr)),obj.tolResidual);
            % cg   = obj.createSolver(obj.createIdentityPreconditioner(),zeros(size(RHSr)),obj.tolResidual);
            % [uPCG,residualPCG,errPCG,errAnormPCG] = pcg.solve(LHSr,RHSr,xSol);
            % [uCG,residualCG,errCG,errAnormCG]     = cg.solve(LHSr,RHSr,xSol);
            % obj.plotResidual(residualPCG,residualCG)
        end

    end

    methods (Access = private)

        function init(obj)
            obj.nSubdomains   = [15 8]; %nx ny
            obj.fileNameEIFEM = './Tutorials/OfflineResults/Lattice2param/parametrizedEIFEM_lattice2paramConforming.mat';
            obj.tolSameNode   = 1e-10;
            obj.solverType    = 'REDUCED';
            obj.tolResidual   = 1e-8;
            obj.young         = 1;
            obj.poisson       = 1/3;
            obj.xmin          = -1;
            obj.xmax          = 1;
            obj.ymin          = -1;
            obj.ymax          = 1;
            obj.Nr            = 4;   % as in the training (LatticeTraining2param)
            obj.Ntheta        = 4;
            obj.muMin         = [0.06 0.06];   % training range [tFrame h]
            obj.muMax         = [0.385 0.385];
            % Random (tFrame,h) per cell. The cells are meshed with
            % meshLattice2paramConforming, whose edge nodes do not depend on
            % the parameters, so the fine mesh is conforming.
            rng(0);
            nElem  = prod(obj.nSubdomains);
            obj.mu = obj.muMin + (obj.muMax-obj.muMin).*rand(nElem,2);
        end

        function [mD,iC,lG,iCR,discMesh,bS] = createMesh(obj)
            mSbd = obj.createSubDomainMeshes();
            bS   = obj.referenceMesh.createBoundaryMesh();
            [mD,iC,lG,iCR,discMesh] = obj.createMeshDomain(mSbd);
        end

        function mSbd = createSubDomainMeshes(obj)
            % Subdomain (jDom,iDom) is coarse element (jDom-1)*nX + iDom.
            nX = obj.nSubdomains(1);
            nY = obj.nSubdomains(2);
            Lx = obj.xmax-obj.xmin;
            Ly = obj.ymax-obj.ymin;
            mSbd = cell(nY,nX);
            for jDom = 1:nY
                for iDom = 1:nX
                    muE      = obj.mu((jDom-1)*nX + iDom,:);
                    refMesh  = meshLattice2paramConforming(Lx/2,muE(1),muE(2),muE(2),obj.Nr,obj.Ntheta);
                    coord0   = refMesh.coord;
                    s.coord  = [coord0(:,1)+Lx*(iDom-1), coord0(:,2)+Ly*(jDom-1)];
                    s.connec = refMesh.connec;
                    mSbd{jDom,iDom} = Mesh.create(s);
                end
            end
            obj.referenceMesh = mSbd{1,1};
        end

        function [mD,iC,lG,iCR,discMesh] = createMeshDomain(obj,mSbd)
            s.nsubdomains   = obj.nSubdomains;
            s.meshReference = obj.referenceMesh;
            s.tolSameNode   = obj.tolSameNode;
            s.meshSbd       = mSbd;
            m = MeshJoiner(s);
            [mD,iC,~,lG,iCR,discMesh] = m.create();
        end

        function mCoarse = createCoarseMesh(obj)
            s.nsubdomains   = obj.nSubdomains; %nx ny
            s.meshReference = obj.createReferenceCoarseMesh();
            s.tolSameNode   = obj.tolSameNode;
            mRVECoarse      = MeshCreatorFromRVE.create(s);
            [mCoarse,~,~]   = mRVECoarse.create();
        end

        function cMesh = createReferenceCoarseMesh(obj)
            % Corner order of the coarse DOFs in the training (CoarseFunctions)
            coord = [obj.xmin obj.ymin;
                     obj.xmax obj.ymin;
                     obj.xmax obj.ymax;
                     obj.xmin obj.ymax];
            s.coord  = coord;
            s.connec = [1 2 3 4];
            cMesh = Mesh.create(s);
        end

        function bcApplier = createBCapplier(obj)
            s.mesh               = obj.mesh;
            s.boundaryConditions = obj.boundaryConditions;
            bcApplier            = BCApplier(s);
        end

        function material = createMaterial(obj,mesh)
            N      = mesh.ndim;
            E      = ConstantFunction.create(obj.young,mesh);
            nu     = ConstantFunction.create(obj.poisson,mesh);
            lam    = LameParametersConverter;
            mu     = Expand(lam.computeShearFromYoungAndPoisson(E,nu),4);
            lambda = Expand(lam.computeLambdaFromYoungAndPoisson(E,nu,N),4);
            I      = ConstantFunction.create(eye4D(N),mesh);
            IxI    = ConstantFunction.create(kronEye(N),mesh);
            material = 2*mu.*I + lambda.*IxI;
        end

        function [bC,Dir] = createBoundaryConditions(obj)
            minx = min(obj.mesh.coord(:,1));
            maxx = max(obj.mesh.coord(:,1));
            tolBound = obj.tolSameNode;
            isLeft   = @(coor) (abs(coor(:,1) - minx) < tolBound);
            isRight  = @(coor) (abs(coor(:,1) - maxx) < tolBound);

            Dir{1}.domain    = @(coor) isLeft(coor);
            Dir{1}.direction = [1,2];
            Dir{1}.value     = 0;
            dirichletFun = DirichletCondition(obj.mesh, Dir{1});

            PL.domain    = @(coor) isRight(coor);
            PL.direction = 2;
            PL.value     = -0.001;
            pointload = TractionLoad(obj.mesh,PL,'DIRAC');

            s.pointloadFun = pointload;
            s.dirichletFun = dirichletFun;
            s.periodicFun  = [];
            s.mesh         = obj.mesh;
            bC             = BoundaryConditions(s);
        end

        function [LHSr,RHSr] = createElasticProblem(obj)
            u          = LagrangianFunction.create(obj.mesh,obj.mesh.ndim,'P1');
            material   = obj.createMaterial(obj.mesh);
            [lhs,LHSr] = obj.computeStiffnessMatrix(obj.mesh,u,material);
            RHSr       = obj.computeForces(lhs,u);
        end

        function [LHS,LHSr] = computeStiffnessMatrix(obj,mesh,dispFun,C)
            LHS  = IntegrateLHS(@(u,v) DDP(SymGrad(v),DDP(C,SymGrad(u))),dispFun,dispFun,mesh,'Domain',2);
            LHSr = obj.bcApplier.fullToReducedMatrixDirichlet(LHS);
        end

        function RHS = computeForces(obj,stiffness,u)
            bc  = obj.boundaryConditions;
            t   = bc.tractionFun;
            rhs = zeros(u.nDofs,1);
            if ~isempty(t)
                for i = 1:numel(t)
                    rhs = rhs + t(i).computeRHS(u);
                end
            end
            if strcmp(obj.solverType,'REDUCED')
                dirich  = bc.dirichlet_dofs;
                dirichV = bc.dirichlet_vals;
                if ~isempty(dirich)
                    rhs = rhs - stiffness(:,dirich)*dirichV;
                end
            end
            RHS = obj.bcApplier.fullToReducedVectorDirichlet(rhs);
        end

        function Meifem = createEIFEMPreconditioner(obj,dir,iC,lG,bS,iCR,dMesh)
            ss.ddDofManager = obj.createDomainDecompositionDofManager(iC,lG,bS,obj.referenceMesh,iCR);
            ss.EIFEMsolver  = obj.createEIFEM(dir,dMesh);
            ss.bcApplier    = obj.bcApplier;
            ss.dMesh        = dMesh;
            ss.type         = 'EIFEM';
            Meifem = Preconditioner.create(ss);
        end

        function mu = createParameterField(obj,coarseMesh)
            s.mesh    = coarseMesh;
            s.ndimf   = 2;
            s.order   = 'P0';
            s.fValues = obj.mu;
            mu.fun    = LagrangianFunction(s);
        end

        function eifem = createEIFEM(obj,dir,dMesh)
            s.RVE     = TrainedRVE(obj.fileNameEIFEM);
            s.mesh    = obj.createCoarseMesh();
            s.DirCond = dir;
            s.mu      = obj.createParameterField(s.mesh);
            s.meshRef = dMesh;
            eifem     = EIFEMnonPeriodic(s);
        end

        function d = createDomainDecompositionDofManager(obj,iC,lG,bS,mR,iCR)
            s.nSubdomains             = obj.nSubdomains;
            s.interfaceConnec         = iC;
            s.interfaceConnecReshaped = iCR;
            s.locGlobConnec           = lG;
            s.nBoundaryNodes          = bS{1}.mesh.nnodes;
            s.nReferenceNodes         = mR.nnodes;
            s.nNodes                  = obj.mesh.nnodes;
            s.nDimf                   = obj.mesh.ndim;
            d = DomainDecompositionDofManager(s);
        end

        function Milu = createILUpreconditioner(obj,LHS)
            s.LHS  = LHS;
            s.type = 'ILU';
            Milu = Preconditioner.create(s);
        end

        function M = createMultiplicativePreconditioner(obj,varargin)
            s.varargin = varargin;
            s.type     = 'Multiplicative';
            M = Preconditioner.create(s);
        end

        function Mmult = createPreconditioner(obj,dir,iC,lG,bS,iCR,discMesh,LHSr)
            Meifem = obj.createEIFEMPreconditioner(dir,iC,lG,bS,iCR,discMesh);
            Milu   = obj.createILUpreconditioner(LHSr);
            Mmult  = obj.createMultiplicativePreconditioner(Milu,Meifem,Milu);
        end

        function M = createIdentityPreconditioner(obj)
            M.apply  = @(~,r) r;
            M.update = @() [];
        end

        function solver = createSolver(obj,P,x0,tol)
            s.x0             = x0;
            s.preconditioner = P;
            s.tol            = tol;
            solver = PCG(s);
        end

        function plotResidual(obj,residualPCG,residualCG)
            figure
            plot(residualPCG,'linewidth',2)
            hold on
            plot(residualCG,'linewidth',2)
            set(gca, 'YScale', 'log')
            legend({'CG + ILU-EIFEM-ILU','CG'},'FontSize',12)
            xlabel('Iteration')
            ylabel('Residual')
        end

    end

end
