classdef TutorialTopOptPerleLattice < handle
    properties (Access = public)
        complianceHistory
    end
    properties (Access = private)
        caseName
        inputNames
        networkFile
        start
        young
        domainSize
        divisions
        clampLength
        loadLength
        totalLoad
        volumeTarget
        mU
        fullDensity
        normalizationDensity
        initialXiBar
        initialOrientation
        orientationFilterRadius
        etaStar
        delta
        tauMax
        maxIter
    end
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
        compliance0
    end
    methods (Access = public)
        function obj = TutorialTopOptPerleLattice(changes)
            obj.init();
            if nargin > 0
                obj.applyChanges(changes);
            end
            obj.createNames();
            obj.createMesh();
            obj.createDesignVariable();
            obj.createFilters();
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
            obj.caseName                = '';
            obj.inputNames              = {'rho','xiBar','a'};
            obj.networkFile             = '';
            obj.start                   = 'full';
            obj.young                   = 15;
            obj.domainSize              = [20,20];
            obj.divisions               = [80,80];
            obj.clampLength             = 10;
            obj.loadLength              = 1;
            obj.totalLoad               = -1;
            obj.volumeTarget            = 0.3;
            obj.mU                      = 0.99;
            obj.fullDensity             = 0.99;
            obj.normalizationDensity    = 0.99;
            obj.initialXiBar            = 0.5;
            obj.initialOrientation      = 0;
            obj.orientationFilterRadius = 3;
            obj.etaStar                 = 0.1;
            obj.delta                   = 0.01;
            obj.tauMax                  = 1000;
            obj.maxIter                 = 1000;
        end
        function applyChanges(obj,changes)
            names = fieldnames(changes);
            for i = 1:numel(names)
                obj.(names{i}) = changes.(names{i});
            end
        end
        function createNames(obj)
            name = strjoin(obj.inputNames,'_');
            if isempty(obj.caseName)
                obj.caseName = ['perle_',name,'_',obj.start];
            end
            if isempty(obj.networkFile)
                obj.networkFile = ['latticeNN_',name];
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
            nFields = numel(obj.inputNames);
            fields  = cell(1,nFields);
            for i = 1:nFields
                value     = obj.computeInitialValue(obj.inputNames{i},density);
                fields{i} = obj.createUniformField(value);
            end
            sD.fields   = fields;
            sD.type     = 'MultiField';
            sD.plotting = plotting;
            design      = DesignVariable.create(sD);
        end
        function value = computeInitialValue(obj,name,density)
            switch name
                case 'rho'
                    value = density;
                case 'xiBar'
                    value = obj.initialXiBar;
                case {'m1','m2'}
                    value = sqrt(1-density);
                case {'a','theta'}
                    value = obj.initialOrientation;
            end
        end
        function f = createUniformField(obj,value)
            s.fHandle = @(x) value*ones(size(x(1,:,:)));
            s.ndimf   = 1;
            s.mesh    = obj.mesh;
            f         = AnalyticalFunction(s).project('P1');
        end
        function createFilters(obj)
            h           = obj.mesh.computeMeanCellSize();
            nFields     = numel(obj.inputNames);
            obj.filters = cell(1,nFields);
            for i = 1:nFields
                if any(strcmp(obj.inputNames{i},{'a','theta'}))
                    obj.filters{i} = obj.createFilter(obj.orientationFilterRadius*h);
                else
                    obj.filters{i} = obj.createFilter(0);
                end
            end
        end
        function f = createFilter(obj,epsilon)
            s.mesh  = obj.mesh;
            s.trial = LagrangianFunction.create(obj.mesh,1,'P1');
            if epsilon == 0
                s.filterType = 'LUMP';
                f = Filter.create(s);
            else
                s.filterType   = 'PDE';
                s.boundaryType = 'Neumann';
                s.metric       = 'Isotropy';
                f = Filter.create(s);
                f.updateEpsilon(epsilon);
            end
        end
        function createMaterial(obj)
            s.fileName       = obj.networkFile;
            s.mesh           = obj.mesh;
            s.young          = obj.young;
            s.parameterNames = obj.inputNames;
            hm     = LatticeHomogenizedMaterialsReader(s);
            obj.C  = @(designVariables) hm.obtainTensor(designVariables);
            obj.dC = @(designVariables) hm.obtainTensorDerivatives(designVariables);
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
            s.filters                    = obj.filters;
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
            s.mesh             = obj.mesh;
            s.test             = LagrangianFunction.create(obj.mesh,1,'P1');
            s.volumeTarget     = obj.volumeTarget;
            s.volumeFieldIndex = obj.computeVolumeFieldIndex();
            s.uMesh            = obj.createBaseDomain();
            obj.volume         = VolumeConstraint(s);
        end
        function index = computeVolumeFieldIndex(obj)
            if strcmp(obj.inputNames{1},'rho')
                index = 1;
            else
                index = [1,2];
            end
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
            test    = LagrangianFunction.create(obj.mesh,1,'P1');
            trial   = LagrangianFunction.create(obj.mesh,1,'P1');
            MSingle = IntegrateLHS(@(u,v) DP(v,u),test,trial,obj.mesh,'Domain');
            MSingle = diag(sum(MSingle,1));
            nFields = obj.designVariable.obtainNumberVariables();
            M       = kron(speye(nFields),MSingle);
        end
        function limits = createFieldLimits(obj)
            nFields = numel(obj.inputNames);
            limits  = cell(1,nFields);
            for i = 1:nFields
                switch obj.inputNames{i}
                    case 'rho'
                        limits{i} = [1-obj.mU^2,obj.fullDensity];
                    case 'xiBar'
                        limits{i} = [0,1];
                    case {'m1','m2'}
                        limits{i} = [0,obj.mU];
                    case 'a'
                        limits{i} = [-1,1];
                    case 'theta'
                        limits{i} = [-pi/4,pi/4];
                end
            end
        end
        function createPrimalUpdater(obj)
            fields = obj.designVariable.obtainDomainFunction();
            limits = obj.createFieldLimits();
            s.lb   = [];
            s.ub   = [];
            for i = 1:numel(fields)
                n    = numel(fields{i}.fValues);
                s.lb = [s.lb; limits{i}(1)*ones(n,1)];
                s.ub = [s.ub; limits{i}(2)*ones(n,1)];
            end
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
            fields        = obj.designVariable.fields;
            design.coord  = obj.mesh.coord;
            design.connec = obj.mesh.connec;
            for i = 1:numel(fields)
                design.(obj.inputNames{i}) = obj.filters{i}.compute(fields{i},2).fValues;
            end
            if ~isfield(design,'rho')
                design.rho = 1 - design.m1.*design.m2;
            end
            design.inputNames = obj.inputNames;
            design.compliance = obj.complianceHistory;
            save(obj.getDesignFile(),'-struct','design');
        end
        function plotFields(obj)
            d      = load(obj.getDesignFile());
            limits = obj.createFieldLimits();
            for i = 1:numel(obj.inputNames)
                name = obj.inputNames{i};
                obj.plotField(d,d.(name),name,limits{i},parula);
            end
            obj.plotField(d,d.rho,'rho_bw',[0,1],flipud(gray));
        end
        function plotField(obj,d,values,name,limits,map)
            figure('Color','w');
            patch('Faces',d.connec,'Vertices',d.coord,'FaceVertexCData',mean(values(d.connec),2), ...
                'FaceColor','flat','EdgeColor','none');
            axis equal
            axis off
            colormap(gca,map);
            caxis(limits);
            colorbar;
            title(name,'Interpreter','none');
            print(gcf,sprintf('%s_%s.png',obj.caseName,name),'-dpng','-r300');
        end
    end
end