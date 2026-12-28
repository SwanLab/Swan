classdef Tutorial15_2_EIFEMfromDataAuxetic2D < handle

    properties (GetAccess = public, SetAccess = private)
        data
        uMesh         % UnfittedMesh of the inclusion (Weak / Void)
        u
        solEIFEM     
        solILU       
    end

    properties (Access = private)
        nSubdomains
        tolResidual
        tolSameNode
        settings
        referenceMesh
        mesh
        boundaryConditions
        bcApplier
    end

    methods (Access = public)

        function obj = Tutorial15_2_EIFEMfromDataAuxetic2D()
            close all
            obj.init();
            obj.data = obj.createData();     % or: obj.data = load('sample.mat');
            obj.solveElasticProblem();
            obj.plotConvergence();
        end

    end

    methods (Access = private)

        function init(obj)
            obj.nSubdomains = [10 3];               % nx ny
            obj.tolResidual = 1e-8;
            obj.tolSameNode = 1e-10;
        end

        %% Data struct (T, Kcoarse, mesh, settings), same as the .mat

        function data = createData(obj)
            % REFERENCE CELL MESH
            m.meshSource = 'Generated';            % Generated / Imported
            m.meshFile   = 'DEF_Q4auxL_1';         % Just for imported mesh
            m.ndim       = 2;
            m.nelem      = [40 40];                % Just for generated mesh
            m.bounds     = [3 2];                  % Just for generated mesh

            % GEOMETRY
            g.type        = 'Auxetic';
            g.length      = 2;
            g.height      = 2;
            g.xCoorCenter = 1.5;
            g.yCoorCenter = 1;
            g.theta       = 58;
            g.beta        = 64;
            g.thickness   = 0.3;

            % COARSE OPERATORS (CoarseOperatorGenerator inputs)
            s.inclusionType    = 'Weak';                % Weak / Void
            s.basisType        = 'ContinuousWeak';       % Continuous / Discontinuous / ContinuousWeak
            s.method           = 'Multiscale';     % Multiscale / EIFEM (2nd condensation)
            s.young            = 1;
            s.poisson          = 1/3;
            s.nSubdomains      = [5 5];             % Just for EIFEM
            s.domainIndices    = [3 3];             % Just for EIFEM
            s.coarseOrder      = 1;
            s.dirac            = true;
            s.plotSolidMapping = false;
            s.geometry         = g;
            s.bounds           = m.bounds;
            s.mesh             = ReferenceCellMesh(m).create();
            switch s.inclusionType
                case 'Void'      % holes: the problem mesh is the cut mesh
                    [s.mesh, obj.uMesh] = ReferenceCellMesh.cut(s.mesh, g);
                case 'Weak'      % soft inclusion: full mesh, uMesh only describes the inclusion
                    [~, obj.uMesh]      = ReferenceCellMesh.cut(s.mesh, g);
            end
            data = CoarseOperatorGenerator(s).compute();
        end

        %% Elastic problem (everything read from obj.data)

        function solveElasticProblem(obj)
            obj.settings                    = obj.data.settings;
            obj.referenceMesh               = obj.data.mesh;
            bS                              = obj.referenceMesh.createBoundaryMesh();
            [obj.mesh,~,iC,lG,iCR,discMesh] = obj.createMeshDomain();
            [obj.boundaryConditions,dir]    = obj.createBoundaryConditions();
            obj.bcApplier                   = obj.createBCapplier();
            [LHSr,RHSr]                     = obj.createElasticProblem();
            Milu                            = obj.createILUpreconditioner(LHSr);
            Pmult                           = obj.createPreconditioner(dir,iC,lG,bS,iCR,discMesh,Milu);
            xSol                            = LHSr\RHSr;           

            [obj.solEIFEM,obj.u] = obj.solvePCG(Pmult,LHSr,RHSr,xSol);
            obj.solILU           = obj.solvePCG(Milu,LHSr,RHSr,xSol);
        end

        function [s,u] = solvePCG(obj,P,LHS,RHS,xSol)
            solver = obj.createSolver(P,zeros(size(RHS)),obj.tolResidual);
            [u,s.residual,s.error,s.errAnorm] = solver.solve(LHS,RHS,xSol);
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
            maxy = max(obj.mesh.coord(:,2));
            tolBound = obj.tolSameNode;
            isLeft   = @(coor) (abs(coor(:,1) - minx) < tolBound);
            isRight  = @(coor) (abs(coor(:,1) - maxx) < tolBound);

            Dir{1}.domain    = @(coor) isLeft(coor);
            Dir{1}.direction = [1,2];
            Dir{1}.value     = 0;

            dirichletFun = [];
            for i = 1:numel(Dir)
                dirichletFun = [dirichletFun, DirichletCondition(obj.mesh, Dir{i})];
            end

            PL.domain    = @(coor) isRight(coor);
            PL.direction = 2;
            PL.value     = -1;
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

        function material = createMaterial(obj)
            s = obj.settings;
            switch s.inclusionType
                case 'Weak'  
                    m.mesh    = obj.mesh;
                    m.geomFun = GeometricalFunction(s.geometry);
                    m.bounds  = s.bounds;
                    m.E       = s.young;
                    m.nu      = s.poisson;
                    material  = MaterialTraining(m).create();
                otherwise       
                    material  = obj.createIsotropicMaterial();
            end
        end

        function material = createIsotropicMaterial(obj)
            N   = obj.mesh.ndim;
            E   = ConstantFunction.create(obj.settings.young,obj.mesh);
            nu  = ConstantFunction.create(obj.settings.poisson,obj.mesh);
            lam = LameParametersConverter;
            mu     = lam.computeShearFromYoungAndPoisson(E,nu);     mu     = Expand(mu,4);
            lambda = lam.computeLambdaFromYoungAndPoisson(E,nu,N);  lambda = Expand(lambda,4);
            I      = ConstantFunction.create(eye4D(N),obj.mesh);
            IxI    = ConstantFunction.create(kronEye(N),obj.mesh);
            material = 2*mu.*I + lambda.*IxI;
        end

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

        function Mmult = createPreconditioner(obj,dir,iC,lG,bS,iCR,discMesh,Milu)
            Meifem = obj.createEIFEMPreconditioner(TrainedRVE(obj.data),dir,iC,lG,bS,iCR,discMesh);
            Mmult  = obj.createMultiplicativePreconditioner(Milu,Meifem,Milu);
        end

        function Meifem = createEIFEMPreconditioner(obj,oper,dir,iC,lG,bS,iCR,dMesh)
            ss.ddDofManager = obj.createDomainDecompositionDofManager(iC,lG,bS,iCR);
            ss.EIFEMsolver  = obj.createEIFEM(oper,dir);
            ss.bcApplier    = obj.bcApplier;
            ss.dMesh        = dMesh;
            ss.type         = 'EIFEM';
            Meifem          = Preconditioner.create(ss);
        end

        function eifem = createEIFEM(obj,oper,dir)
            s.RVE         = oper;
            s.mesh        = obj.createCoarseMesh();
            s.DirCond     = dir;
            s.nSubdomains = obj.nSubdomains;
            eifem         = EIFEM(s);
        end

        function mCoarse = createCoarseMesh(obj)
            basis = obj.settings.basisType;
            if isfield(obj.data,'coarseCoord'), basis = 'ContinuousWeak'; end   % coarse nodes given
            switch basis
                case 'Continuous'         
                    s.meshReference = obj.createReferenceCoarseMesh();
                case 'Discontinuous'    
                    s.meshReference = obj.createDiscReferenceCoarseMesh();
                case 'ContinuousWeak'    
                    c.coord         = obj.data.coarseCoord;
                    c.connec        = 1:size(c.coord,1);
                    s.meshReference = Mesh.create(c);
            end
            s.nsubdomains = obj.nSubdomains;
            s.tolSameNode = obj.tolSameNode;
            mRVECoarse    = MeshCreatorFromRVE.create(s);
            [mCoarse,~,~] = mRVECoarse.create();
        end

        function cMesh = createReferenceCoarseMesh(obj)
            x = obj.referenceMesh.coord;
            xmin = min(x(:,1)); xmax = max(x(:,1));
            ymin = min(x(:,2)); ymax = max(x(:,2));
            s.coord  = [xmin ymin; xmax ymin; xmax ymax; xmin ymax];
            s.connec = [1 2 3 4];
            cMesh    = Mesh.create(s);
        end

        function cMesh = createDiscReferenceCoarseMesh(obj)
            p     = obj.settings.coarseOrder;          
            bS    = obj.referenceMesh.createBoundaryMesh();
            nbd   = numel(bS);
            coord = [];
            for ibd = 1:nbd
                maxCoord = max(bS{ibd}.mesh.coord, [], 1);
                minCoord = min(bS{ibd}.mesh.coord, [], 1);
                if ibd <= nbd/2                     
                    xStart = minCoord;  xEnd = maxCoord;
                else
                    xStart = maxCoord;  xEnd = minCoord;
                end
                t     = (0:p)'/p;
                coord = [coord; xStart + t.*(xEnd - xStart)]; 
            end
            s.coord  = coord;
            s.connec = 1:size(coord,1);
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

        function solver = createSolver(~,P,x0,tol)
            s.x0             = x0;
            s.preconditioner = P;
            s.tol            = tol;
            solver           = PCG(s);
        end

        %% Results

        function plotConvergence(obj)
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
            set(gca,'XScale','log','YScale','log')
            xlabel('Iteration')
            ylabel(yName)
            title(titleName)
            legend({'PCG + ILU-EIFEM-ILU','PCG + ILU'},'Location','southoutside')
        end

    end

end
