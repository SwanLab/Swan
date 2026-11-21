classdef Tutorial05_10_TopOptDensityBoundFormulationMacro < handle

    properties (Access = private)
        mesh
        filterRhoE
        filterRhoI
        filterRhoD
        filterGradientRhoE
        filterGradientRhoI
        filterGradientRhoD
        designVariable
        C
        dC
        physicalProblem
        linearBoundFunction
        complianceRhoE
        complianceRhoI
        complianceRhoD
        volume
        cost
        constraint
        dualVariable
        optimizer
        E0, nu0, E1, nu1
    end

    methods (Access = public)

        function obj = Tutorial05_10_TopOptDensityBoundFormulationMacro()
            obj.init()
            obj.createMesh();
            obj.createDesignVariable();
            obj.createFilterRhoE();
            obj.createFilterRhoI();
            obj.createFilterRhoD();
            obj.createFilterAdjointRhoE();
            obj.createFilterAdointRhoI();
            obj.createFilterAdjointRhoD();
            obj.createMaterial();
            obj.createElasticProblem();
            obj.createLinearBoundFunction();
            obj.createComplianceBoundConstraintRhoE();
            obj.createComplianceBoundConstraintRhoI();
            obj.createComplianceBoundConstraintRhoD();
            obj.createVolumeConstraintWithBound();
            obj.createCost();
            obj.createConstraint();
            obj.createDualVariable();
            obj.createOptimizer();
        end

    end

    methods (Access = private)

        function init(obj)
            close all;
            obj.E0  = 1e-3;
            obj.nu0 = 1/3;
            obj.E1  = 1;
            obj.nu1 = 1/3;
        end

        function createMesh(obj)
            obj.mesh = TriangleMesh(2,1,100,50);
        end

        function createDesignVariable(obj)
            s.fHandle  = @(x) ones(size(x(1,:,:)));
            s.ndimf    = 1;
            s.mesh     = obj.mesh;
            aFun       = AnalyticalFunction(s);
            s.fun      = aFun.project('P1');
            s.mesh     = obj.mesh;
            s.type     = 'DensityAndBound';
            s.plotting = true;
            dens       = DesignVariable.create(s);
            obj.designVariable = dens;
        end

        function createFilterRhoE(obj)
            s.filterType = 'FilterAndProject';
            s.mesh       = obj.mesh;
            s.trial      = LagrangianFunction.create(obj.mesh,1,'P1');
            s.filterStep = 'PDE';
            s.eta        = 0.75; % ERODED
            s.beta       = 1;
            f            = Filter.create(s);
            obj.filterRhoE = f;
        end

        function createFilterRhoI(obj)
            s.filterType = 'FilterAndProject';
            s.mesh       = obj.mesh;
            s.trial      = LagrangianFunction.create(obj.mesh,1,'P1');
            s.filterStep = 'PDE';
            s.eta        = 0.5; % INTERMEDIATE
            s.beta       = 1;
            f            = Filter.create(s);
            obj.filterRhoI = f;
        end

        function createFilterRhoD(obj)
            s.filterType = 'FilterAndProject';
            s.mesh       = obj.mesh;
            s.trial      = LagrangianFunction.create(obj.mesh,1,'P1');
            s.filterStep = 'PDE';
            s.eta        = 0.25; % DILATED
            s.beta       = 1;
            f            = Filter.create(s);
            obj.filterRhoD = f;
        end

        function createFilterAdjointRhoE(obj)
            s.filterType = 'FilterAdjointAndProject';
            s.mesh       = obj.mesh;
            s.trial      = LagrangianFunction.create(obj.mesh,1,'P1');
            s.filterStep = 'PDE';
            s.eta        = 0.75; % ERODED
            s.beta       = 1;
            f            = Filter.create(s);
            obj.filterGradientRhoE = f;
        end

        function createFilterAdointRhoI(obj)
            s.filterType = 'FilterAdjointAndProject';
            s.mesh       = obj.mesh;
            s.trial      = LagrangianFunction.create(obj.mesh,1,'P1');
            s.filterStep = 'PDE';
            s.eta        = 0.5; % INTERMEDIATE
            s.beta       = 1;
            f            = Filter.create(s);
            obj.filterGradientRhoI = f;
        end

        function createFilterAdjointRhoD(obj)
            s.filterType = 'FilterAdjointAndProject';
            s.mesh       = obj.mesh;
            s.trial      = LagrangianFunction.create(obj.mesh,1,'P1');
            s.filterStep = 'PDE';
            s.eta        = 0.25; % DILATED
            s.beta       = 1;
            f            = Filter.create(s);
            obj.filterGradientRhoD = f;
        end

        function createMaterial(obj)
            N      = obj.mesh.ndim;
            muA    = LameParametersConverter.computeShearFromYoungAndPoisson(obj.E0,obj.nu0);
            kappaA = LameParametersConverter.computeBulkFromYoungAndPoisson(obj.E0,obj.nu0,N);
            muB    = LameParametersConverter.computeShearFromYoungAndPoisson(obj.E1,obj.nu1);
            kappaB = LameParametersConverter.computeBulkFromYoungAndPoisson(obj.E1,obj.nu1,N);

            mu     = @(rho) SimpAllInterpolator.computeMu(muA,muB,kappaA,kappaB,rho,N); mu = @(rho) Expand(mu(rho),4);
            kappa  = @(rho) SimpAllInterpolator.computeKappa(muA,muB,kappaA,kappaB,rho,N); kappa = @(rho) Expand(kappa(rho),4);
            lambda = @(rho) LameParametersConverter.computeLambdaFromBulkAndShear(kappa(rho),mu(rho),N);
            I      = ConstantFunction.create(eye4D(N),obj.mesh);
            IxI    = ConstantFunction.create(kronEye(N),obj.mesh);
            obj.C  = @(rho) 2*mu(rho{1}).*I + lambda(rho{1}).*IxI;

            dmu     = @(rho) SimpAllInterpolator.computeMuDerivative(muA,muB,kappaA,kappaB,rho,N); dmu = @(rho) Expand(dmu(rho),4);
            dkappa  = @(rho) SimpAllInterpolator.computeKappaDerivative(muA,muB,kappaA,kappaB,rho,N); dkappa = @(rho) Expand(dkappa(rho),4);
            dlambda = @(rho) LameParametersConverter.computeLambdaFromBulkAndShear(dkappa(rho),dmu(rho),N);
            obj.dC  = @(rho) {2*dmu(rho{1}).*I + dlambda(rho{1}).*IxI};
        end

        function createElasticProblem(obj)
            s.mesh = obj.mesh;
            s.scale = 'MACRO';
            s.material = [];
            s.dim = '2D';
            s.boundaryConditions = obj.createBoundaryConditions();
            s.interpolationType = 'LINEAR';
            s.solverType = 'REDUCED';
            s.solverMode = 'DISP';
            s.solverCase = DirectSolver();
            fem = ElasticProblem(s);
            obj.physicalProblem = fem;
        end

        function createLinearBoundFunction(obj)
            obj.linearBoundFunction = LinearBoundFunction();
        end

        function c = createComplianceFromConstiutive(obj)
            s.mesh         = obj.mesh;
            s.stateProblem = obj.physicalProblem;
            c = ComplianceFromConstitutiveTensor(s);
        end

        function createComplianceBoundConstraintRhoE(obj)
            s.mesh                        = obj.mesh;
            s.filterDesignVariable        = obj.filterRhoE;
            s.filterGradient              = obj.filterGradientRhoE;
            s.complainceFromConstitutive  = obj.createComplianceFromConstiutive();
            s.C                           = obj.C;
            s.dC                          = obj.dC;
            c = ComplianceWithBoundConstraint(s);
            obj.complianceRhoE = c;
        end

        function createComplianceBoundConstraintRhoI(obj)
            s.mesh                        = obj.mesh;
            s.filterDesignVariable        = obj.filterRhoI;
            s.filterGradient              = obj.filterGradientRhoI;
            s.complainceFromConstitutive  = obj.createComplianceFromConstiutive();
            s.C                           = obj.C;
            s.dC                          = obj.dC;
            c = ComplianceWithBoundConstraint(s);
            obj.complianceRhoI = c;
        end

        function createComplianceBoundConstraintRhoD(obj)
            s.mesh                        = obj.mesh;
            s.filterDesignVariable        = obj.filterRhoD;
            s.filterGradient              = obj.filterGradientRhoD;
            s.complainceFromConstitutive  = obj.createComplianceFromConstiutive();
            s.C                           = obj.C;
            s.dC                          = obj.dC;
            c = ComplianceWithBoundConstraint(s);
            obj.complianceRhoD = c;
        end

        function uMesh = createBaseDomain(obj)
            levelSet         = -ones(obj.mesh.nnodes,1);
            s.backgroundMesh = obj.mesh;
            s.boundaryMesh   = obj.mesh.createBoundaryMesh();
            uMesh = UnfittedMesh(s);
            uMesh.compute(levelSet);
        end

        function createVolumeConstraintWithBound(obj)
            s.mesh         = obj.mesh;
            s.test = LagrangianFunction.create(obj.mesh,1,'P1');
            s.volumeTarget = 0.4;
            s.uMesh = obj.createBaseDomain();
            v              = VolumeConstraintWithBound(s);
            obj.volume = v;
        end

        function createCost(obj)
            s.shapeFunctions{1} = obj.linearBoundFunction;
            s.weights           = 1;
            s.Msmooth           = obj.createMassMatrix();
            obj.cost            = Cost(s);
        end

        function M = createMassMatrix(obj)
            n = obj.mesh.nnodes;
            h = obj.mesh.computeMinCellSize();
            M = h^2*eye(n);
            M(n+1,n+1) = 1;
        end

        function createConstraint(obj)
            s.shapeFunctions{1} = obj.complianceRhoE;
            s.shapeFunctions{2} = obj.complianceRhoI;
            s.shapeFunctions{3} = obj.complianceRhoD;
            s.shapeFunctions{4} = obj.volume;
            s.Msmooth           = obj.createMassMatrix();
            obj.constraint      = Constraint(s);
        end

        function createDualVariable(obj)
            s.nConstraints   = 4;
            l                = DualVariable(s);
            obj.dualVariable = l;
        end

        function createOptimizer(obj)
            s.monitoring     = true;
            s.cost           = obj.cost;
            s.constraint     = obj.constraint;
            s.designVariable = obj.designVariable;
            s.dualVariable   = obj.dualVariable;
            s.maxIter        = 300;
            s.tolerance      = 1e-8;
            s.constraintCase = {'INEQUALITY','INEQUALITY','INEQUALITY','INEQUALITY'};
            s.ub             = [ones(obj.mesh.nnodes,1);1000];
            s.lb             = [zeros(obj.mesh.nnodes,1);-1000];
            s.gif            = false;
            s.gifName        = [];
            s.printing       = false;
            s.printName      = [];
            opt              = OptimizerMMA(s);
            opt.solveProblem();
            obj.optimizer = opt;
        end

        function bc = createBoundaryConditions(obj)
            xMax    = max(obj.mesh.coord(:,1));
            yMax    = max(obj.mesh.coord(:,2));
            isDir   = @(coor)  abs(coor(:,1))==0;
            isForce = @(coor)  (abs(coor(:,1))==xMax & abs(coor(:,2))>=0.3*yMax & abs(coor(:,2))<=0.7*yMax);

            sDir{1}.domain    = @(coor) isDir(coor);
            sDir{1}.direction = [1,2];
            sDir{1}.value     = 0;

            sPL{1}.domain    = @(coor) isForce(coor);
            sPL{1}.direction = 2;
            sPL{1}.value     = -1;

            dirichletFun = [];
            for i = 1:numel(sDir)
                dir = DirichletCondition(obj.mesh, sDir{i});
                dirichletFun = [dirichletFun, dir];
            end
            s.dirichletFun = dirichletFun;

            pointloadFun = [];
            for i = 1:numel(sPL)
                pl = TractionLoad(obj.mesh, sPL{i}, 'DIRAC');
                pointloadFun = [pointloadFun, pl];
            end
            s.pointloadFun = pointloadFun;

            s.periodicFun  = [];
            s.mesh         = obj.mesh;
            bc = BoundaryConditions(s);
        end
    end
end