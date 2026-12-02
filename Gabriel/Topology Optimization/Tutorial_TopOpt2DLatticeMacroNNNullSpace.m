classdef Tutorial_TopOpt2DLatticeMacroNNNullSpace < handle

    properties (Access = private)
        mesh
        filters
        designVariable
        C
        dC
        physicalProblem
        compliance
        volume
        cost
        constraint
        primalUpdater
        optimizer
    end

    methods (Access = public)

        function obj = Tutorial_TopOpt2DLatticeMacroNNNullSpace()

            obj.init();
            obj.createMesh();
            obj.createDesignVariable();
            obj.createFilters();
            obj.createMaterial();
            obj.createElasticProblem();
            obj.createCompliance();
            obj.createVolumeConstraint();
            obj.createCost();
            obj.createConstraint();
            obj.createPrimalUpdater();
            obj.createOptimizer();

        end

    end

    methods (Access = private)

        function init(obj)

            close all;

        end

        function createMesh(obj)

            obj.mesh = TriangleMesh(2,1,100,50);

        end

        function createDesignVariable(obj)

            sRho.fHandle = @(x) ones(size(x(1,:,:)));
            sRho.ndimf   = 1;
            sRho.mesh    = obj.mesh;

            rhoAnalytical = AnalyticalFunction(sRho);
            rho = rhoAnalytical.project('P1');

            sA.fHandle = @(x) zeros(size(x(1,:,:)));
            sA.ndimf   = 1;
            sA.mesh    = obj.mesh;

            aAnalytical = AnalyticalFunction(sA);
            a = aAnalytical.project('P1');

            sB.fHandle = @(x) ones(size(x(1,:,:)));
            sB.ndimf   = 1;
            sB.mesh    = obj.mesh;

            bAnalytical = AnalyticalFunction(sB);
            b = bAnalytical.project('P1');

            sD.fields   = {rho,a,b};
            sD.type     = 'MultiField';
            sD.plotting = true;

            obj.designVariable = DesignVariable.create(sD);

        end

        function createFilters(obj)

            h = obj.mesh.computeMeanCellSize();

            sRho.filterType = 'LUMP';
            sRho.mesh       = obj.mesh;
            sRho.trial      = LagrangianFunction.create( ...
                obj.mesh,1,'P1');

            filterRho = Filter.create(sRho);

            sA.filterType   = 'PDE';
            sA.mesh         = obj.mesh;
            sA.boundaryType = 'Neumann';
            sA.metric       = 'Isotropy';
            sA.trial        = LagrangianFunction.create( ...
                obj.mesh,1,'P1');

            filterA = Filter.create(sA);
            filterA.updateEpsilon(6*h);

            sB.filterType   = 'PDE';
            sB.mesh         = obj.mesh;
            sB.boundaryType = 'Neumann';
            sB.metric       = 'Isotropy';
            sB.trial        = LagrangianFunction.create( ...
                obj.mesh,1,'P1');

            filterB = Filter.create(sB);
            filterB.updateEpsilon(6*h);

            obj.filters = {filterRho,filterA,filterB};

        end

        function createMaterial(obj)

            s.fileName      = 'latticeNN_Adam_64x3_cholesky';
            s.mesh          = obj.mesh;
            s.young         = 1;
            s.parameterNames = {'rho','a','b'};

            hm = LatticeHomogenizedMaterialsReader(s);

            obj.C = @(designVariables) ...
                hm.obtainTensor(designVariables);

            obj.dC = @(designVariables) ...
                hm.obtainTensorDerivatives(designVariables);

        end

        function createElasticProblem(obj)

            s.mesh               = obj.mesh;
            s.scale              = 'MACRO';
            s.material           = [];
            s.dim                = '2D';
            s.boundaryConditions = obj.createBoundaryConditions();
            s.interpolationType  = 'LINEAR';
            s.solverType         = 'REDUCED';
            s.solverMode         = 'DISP';
            s.solverCase         = DirectSolver();

            obj.physicalProblem = ElasticProblem(s);

        end

        function c = createComplianceFromConstitutive(obj)

            s.mesh         = obj.mesh;
            s.stateProblem = obj.physicalProblem;

            c = ComplianceFromConstitutiveTensor(s);

        end

        function createCompliance(obj)

            s.mesh                       = obj.mesh;
            s.filters                    = obj.filters;
            s.complainceFromConstitutive = ...
                obj.createComplianceFromConstitutive();
            s.C                          = obj.C;
            s.dC                         = obj.dC;

            obj.compliance = ComplianceFunctional(s);

        end

        function uMesh = createBaseDomain(obj)

            levelSet = -ones(obj.mesh.nnodes,1);

            s.backgroundMesh = obj.mesh;
            s.boundaryMesh   = obj.mesh.createBoundaryMesh();

            uMesh = UnfittedMesh(s);

            uMesh.compute(levelSet);

        end

        function createVolumeConstraint(obj)

            s.mesh             = obj.mesh;
            s.test             = LagrangianFunction.create( ...
                obj.mesh,1,'P1');
            s.volumeTarget     = 0.4;
            s.volumeFieldIndex = 1;
            s.uMesh            = obj.createBaseDomain();

            obj.volume = VolumeConstraint(s);

        end

        function createCost(obj)

            s.shapeFunctions{1} = obj.compliance;
            s.weights           = 1;
            s.Msmooth           = obj.createMassMatrix();

            obj.cost = Cost(s);

        end

        function M = createMassMatrix(obj)

            test = LagrangianFunction.create( ...
                obj.mesh,1,'P1');

            trial = LagrangianFunction.create( ...
                obj.mesh,1,'P1');

            MSingle = IntegrateLHS( ...
                @(u,v) DP(v,u), ...
                test, ...
                trial, ...
                obj.mesh, ...
                'Domain');

            MSingle = diag(sum(MSingle,1));

            nFields = obj.designVariable.obtainNumberVariables();

            M = kron(speye(nFields),MSingle);

        end

        function createConstraint(obj)

            s.shapeFunctions{1} = obj.volume;
            s.Msmooth           = obj.createMassMatrix();

            obj.constraint = Constraint(s);

        end

        function createPrimalUpdater(obj)

            fields = obj.designVariable.obtainDomainFunction();

            nRho = numel(fields{1}.fValues);
            nA   = numel(fields{2}.fValues);
            nB   = numel(fields{3}.fValues);

            s.ub = [ ...
                ones(nRho,1); ...
                0.75*ones(nA,1); ...
                3.00*ones(nB,1)];

            s.lb = [ ...
                1e-8*ones(nRho,1); ...
                -0.75*ones(nA,1); ...
                (1/3)*ones(nB,1)];

            s.tauMax = 1000;
            s.tau    = [];

            obj.primalUpdater = ProjectedGradient(s);

        end

        function createOptimizer(obj)

            s.monitoring      = true;
            s.cost            = obj.cost;
            s.constraint      = obj.constraint;
            s.designVariable  = obj.designVariable;
            s.maxIter         = 800;
            s.tolerance       = 1e-8;
            s.constraintCase  = {'EQUALITY'};
            s.primal          = 'PROJECTED GRADIENT';
            s.delta           = 0.01;
            s.etaStar         = 2;
            s.primalUpdater   = obj.primalUpdater;
            s.gif             = false;
            s.gifName         = [];
            s.printing        = false;
            s.printName       = [];

            opt = OptimizerNullSpace(s);

            opt.solveProblem();

            obj.optimizer = opt;

        end

        function bc = createBoundaryConditions(obj)

            xMax = max(obj.mesh.coord(:,1));
            yMax = max(obj.mesh.coord(:,2));

            isDir = @(coor) ...
                abs(coor(:,1)) == 0;

            isForce = @(coor) ...
                (abs(coor(:,1)) == xMax & ...
                abs(coor(:,2)) >= 0.4*yMax & ...
                abs(coor(:,2)) <= 0.6*yMax);

            sDir{1}.domain    = @(coor) isDir(coor);
            sDir{1}.direction = [1,2];
            sDir{1}.value     = 0;

            sPL{1}.domain    = @(coor) isForce(coor);
            sPL{1}.direction = 2;
            sPL{1}.value     = -1;

            dirichletFun = [];

            for i = 1:numel(sDir)

                dir = DirichletCondition( ...
                    obj.mesh, ...
                    sDir{i});

                dirichletFun = [dirichletFun,dir];

            end

            s.dirichletFun = dirichletFun;

            pointloadFun = [];

            for i = 1:numel(sPL)

                pl = TractionLoad( ...
                    obj.mesh, ...
                    sPL{i}, ...
                    'DIRAC');

                pointloadFun = [pointloadFun,pl];

            end

            s.pointloadFun = pointloadFun;
            s.periodicFun  = [];
            s.mesh         = obj.mesh;

            bc = BoundaryConditions(s);

        end

    end

end