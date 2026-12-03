classdef TutorialTopOptPerleSimp < handle
    properties (Access = public)
        complianceHistory
    end
    properties (Access = private)
        caseName
        start
        young
        poisson
        voidRatio
        domainSize
        divisions
        clampLength
        loadLength
        totalLoad
        volumeTarget
        fullDensity
        normalizationDensity
        etaStar
        delta
        tauMax
        maxIter
    end
    properties (Access = private)
        mesh
        filter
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
        compliance0
    end
    methods (Access = public)
        function obj = TutorialTopOptPerleSimp(changes)
            obj.init();
            if nargin > 0
                obj.applyChanges(changes);
            end
            obj.createNames();
            obj.createMesh();
            obj.createDesignVariable();
            obj.createFilter();
            obj.createMaterial();
            obj.createElasticProblem();
            obj.computeComplianceScale();
            obj.createCompliance();
            obj.createVolumeConstraint();
            obj.createCost();
            obj.createConstraint();
            obj.createPrimalUpdater();
        end
        function compute(obj)
            tStart = tic;
            obj.printInitialState();
            obj.createOptimizer();
            obj.complianceHistory = obj.compliance0*obj.optimizer.getCostHistory();
            obj.saveFigures();
            obj.saveDesign();
            obj.plotFields();
            J = obj.complianceHistory;
            fprintf('%s: J(1) = %.4g, max J = %.4g, J(end) = %.4g, %d iterations, %.1f min\n',obj.caseName,J(1),max(J),J(end),numel(J)-1,toc(tStart)/60);
        end
        function file = getDesignFile(obj)
            file = ['design_',obj.caseName,'.mat'];
        end
    end
    methods (Access = private)
        function init(obj)
            close all;
            obj.caseName             = '';
            obj.start                = 'full';
            obj.young                = 15;
            obj.poisson              = 1/3;
            obj.voidRatio            = 1e-3;
            obj.domainSize           = [20,20];
            obj.divisions            = [80,80];
            obj.clampLength          = 10;
            obj.loadLength           = 1;
            obj.totalLoad            = -1;
            obj.volumeTarget         = 0.3;
            obj.fullDensity          = 0.99;
            obj.normalizationDensity = 0.99;
            obj.etaStar              = 0.1;
            obj.delta                = 0.01;
            obj.tauMax               = 1000;
            obj.maxIter              = 1000;
        end
        function applyChanges(obj,changes)
            names = fieldnames(changes);
            for i = 1:numel(names)
                obj.(names{i}) = changes.(names{i});
            end
        end
        function createNames(obj)
            if isempty(obj.caseName)
                obj.caseName = ['perle_simp_',obj.start];
            end
        end
        function createMesh(obj)
            obj.mesh = TriangleMesh(obj.domainSize(1),obj.domainSize(2),obj.divisions(1),obj.divisions(2));
        end
        function createDesignVariable(obj)
            obj.designVariable = obj.createDesign(obj.computeInitialDensity(),true);
        end
        function density = computeInitialDensity(obj)
            switch obj.start
                case 'full'
                    density = obj.fullDensity;
                case 'feasible'
                    density = obj.volumeTarget;
            end
        end
        function design = createDesign(obj,density,plotting)
            s.fHandle   = @(x) density*ones(size(x(1,:,:)));
            s.ndimf     = 1;
            s.mesh      = obj.mesh;
            sD.fun      = AnalyticalFunction(s).project('P1');
            sD.mesh     = obj.mesh;
            sD.type     = 'Density';
            sD.plotting = plotting;
            design      = DesignVariable.create(sD);
        end
        function createFilter(obj)
            s.filterType = 'LUMP';
            s.mesh       = obj.mesh;
            s.trial      = LagrangianFunction.create(obj.mesh,1,'P1');
            obj.filter   = Filter.create(s);
        end
        function createMaterial(obj)
            N       = obj.mesh.ndim;
            muA     = obj.computeMu(obj.voidRatio*obj.young);
            kappaA  = obj.computeKappa(obj.voidRatio*obj.young,N);
            muB     = obj.computeMu(obj.young);
            kappaB  = obj.computeKappa(obj.young,N);
            mu      = @(rho) Expand(SimpAllInterpolator.computeMu(muA,muB,kappaA,kappaB,rho,N),4);
            kappa   = @(rho) Expand(SimpAllInterpolator.computeKappa(muA,muB,kappaA,kappaB,rho,N),4);
            lambda  = @(rho) kappa(rho) - (2/N)*mu(rho);
            dmu     = @(rho) Expand(SimpAllInterpolator.computeMuDerivative(muA,muB,kappaA,kappaB,rho,N),4);
            dkappa  = @(rho) Expand(SimpAllInterpolator.computeKappaDerivative(muA,muB,kappaA,kappaB,rho,N),4);
            dlambda = @(rho) dkappa(rho) - (2/N)*dmu(rho);
            I       = ConstantFunction.create(eye4D(N),obj.mesh);
            IxI     = ConstantFunction.create(kronEye(N),obj.mesh);
            obj.C   = @(rho) 2*mu(rho{1}).*I + lambda(rho{1}).*IxI;
            obj.dC  = @(rho) {2*dmu(rho{1}).*I + dlambda(rho{1}).*IxI};
        end
        function mu = computeMu(obj,E)
            mu = E./(2*(1+obj.poisson));
        end
        function kappa = computeKappa(obj,E,N)
            kappa = E./(N*(1-(N-1)*obj.poisson));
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
            obj.physicalProblem  = ElasticProblem(s);
        end
        function c = createComplianceFromConstitutive(obj)
            s.mesh         = obj.mesh;
            s.stateProblem = obj.physicalProblem;
            c = ComplianceFromConstitutiveTensor(s);
        end
        function s = createComplianceSettings(obj)
            s.mesh                       = obj.mesh;
            s.filter                     = obj.filter;
            s.complainceFromConstitutive = obj.createComplianceFromConstitutive();
            s.C                          = obj.C;
            s.dC                         = obj.dC;
        end
        function computeComplianceScale(obj)
            s               = obj.createComplianceSettings();
            s.value0        = 1;
            physical        = ComplianceFunctional(s);
            obj.compliance0 = physical.computeFunctionAndGradient(obj.createDesign(obj.normalizationDensity,false));
        end
        function createCompliance(obj)
            s              = obj.createComplianceSettings();
            s.value0       = obj.compliance0;
            obj.compliance = ComplianceFunctional(s);
        end
        function createVolumeConstraint(obj)
            s.mesh         = obj.mesh;
            s.test         = LagrangianFunction.create(obj.mesh,1,'P1');
            s.volumeTarget = obj.volumeTarget;
            s.uMesh        = obj.createBaseDomain();
            obj.volume     = VolumeConstraint(s);
        end
        function uMesh = createBaseDomain(obj)
            s.backgroundMesh = obj.mesh;
            s.boundaryMesh   = obj.mesh.createBoundaryMesh();
            uMesh            = UnfittedMesh(s);
            uMesh.compute(-ones(obj.mesh.nnodes,1));
        end
        function createCost(obj)
            s.shapeFunctions{1} = obj.compliance;
            s.weights           = 1;
            s.Msmooth           = obj.createMassMatrix();
            obj.cost            = Cost(s);
        end
        function createConstraint(obj)
            s.shapeFunctions{1} = obj.volume;
            s.Msmooth           = obj.createMassMatrix();
            obj.constraint      = Constraint(s);
        end
        function M = createMassMatrix(obj)
            test  = LagrangianFunction.create(obj.mesh,1,'P1');
            trial = LagrangianFunction.create(obj.mesh,1,'P1');
            M     = IntegrateLHS(@(u,v) DP(v,u),test,trial,obj.mesh,'Domain');
            M     = diag(sum(M,1));
        end
        function createPrimalUpdater(obj)
            s.ub     = 1;
            s.lb     = 0;
            s.tauMax = obj.tauMax;
            s.tau    = [];
            obj.primalUpdater = ProjectedGradient(s);
        end
        function createOptimizer(obj)
            s.monitoring     = true;
            s.cost           = obj.cost;
            s.constraint     = obj.constraint;
            s.designVariable = obj.designVariable;
            s.maxIter        = obj.maxIter;
            s.tolerance      = 1e-8;
            s.constraintCase = {'EQUALITY'};
            s.primal         = 'PROJECTED GRADIENT';
            s.delta          = obj.delta;
            s.etaStar        = obj.etaStar;
            s.primalUpdater  = obj.primalUpdater;
            s.gif            = false;
            s.gifName        = [];
            s.printing       = false;
            s.printName      = [];
            opt = OptimizerNullSpace(s);
            opt.solveProblem();
            obj.optimizer = opt;
        end
        function bc = createBoundaryConditions(obj)
            xMax      = max(obj.mesh.coord(:,1));
            yMid      = max(obj.mesh.coord(:,2))/2;
            tol       = 1e-9;
            yBoundary = unique(obj.mesh.coord(obj.mesh.coord(:,1) == xMax,2));
            spacing   = min(diff(yBoundary));
            traction  = obj.totalLoad/obj.loadLength;
            isClamp        = @(coor) coor(:,1) == 0 & abs(coor(:,2)-yMid) <= obj.clampLength/2 + tol;
            isLoadInterior = @(coor) coor(:,1) == xMax & abs(coor(:,2)-yMid) < obj.loadLength/2 - tol;
            isLoadEnd      = @(coor) coor(:,1) == xMax & abs(abs(coor(:,2)-yMid) - obj.loadLength/2) <= tol;
            sDir.domain    = isClamp;
            sDir.direction = [1,2];
            sDir.value     = 0;
            sPL{1}.domain    = isLoadInterior;
            sPL{1}.direction = 2;
            sPL{1}.value     = traction*spacing;
            sPL{2}.domain    = isLoadEnd;
            sPL{2}.direction = 2;
            sPL{2}.value     = traction*spacing/2;
            s.dirichletFun = DirichletCondition(obj.mesh,sDir);
            s.pointloadFun = [];
            for i = 1:numel(sPL)
                s.pointloadFun = [s.pointloadFun,TractionLoad(obj.mesh,sPL{i},'DIRAC')];
            end
            s.periodicFun = [];
            s.mesh        = obj.mesh;
            bc = BoundaryConditions(s);
        end
        function printInitialState(obj)
            g = obj.volume.computeFunctionAndGradient(obj.designVariable);
            fprintf('%s: initial volume fraction %.4f, target %.2f, normalization compliance %.4g\n', ...
                obj.caseName,(g+1)*obj.volumeTarget,obj.volumeTarget,obj.compliance0);
        end
        function saveFigures(obj)
            figs = findall(0,'Type','figure');
            for k = 1:numel(figs)
                print(figs(k),sprintf('%s_optimization_fig%d.png',obj.caseName,figs(k).Number),'-dpng','-r200');
            end
        end
        function saveDesign(obj)
            design.coord      = obj.mesh.coord;
            design.connec     = obj.mesh.connec;
            design.rho        = obj.filter.compute(obj.designVariable.fun,2).fValues;
            design.compliance = obj.complianceHistory;
            save(obj.getDesignFile(),'-struct','design');
        end
        function plotFields(obj)
            d = load(obj.getDesignFile());
            obj.plotField(d,'rho',parula);
            obj.plotField(d,'rho_bw',flipud(gray));
        end
        function plotField(obj,d,name,map)
            figure('Color','w');
            patch('Faces',d.connec,'Vertices',d.coord,'FaceVertexCData',mean(d.rho(d.connec),2), ...
                'FaceColor','flat','EdgeColor','none');
            axis equal
            axis off
            colormap(gca,map);
            caxis([0,1]);
            colorbar;
            title(name,'Interpreter','none');
            print(gcf,sprintf('%s_%s.png',obj.caseName,name),'-dpng','-r300');
        end
    end
end