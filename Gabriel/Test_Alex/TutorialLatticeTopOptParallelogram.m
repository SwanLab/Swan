classdef TutorialLatticeTopOptParallelogram < handle
    properties (Access = public)
        complianceHistory
    end
    properties (Access = private)
        caseName
        networkFile
        young
        domainSize
        divisions
        clampLength
        loadLength
        totalLoad
        volumeTarget
        mU
        rhoMin
        rhoMax
        initialT
        aLimits
        sLimits
        rLimits
        initialDensity
        initialA
        initialS
        initialR
        normalizationDensity
        rhoMinPlot
        filterRadius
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
        function obj = TutorialLatticeTopOptParallelogram(changes)
            obj.init();
            if nargin > 0
                obj.applyChanges(changes);
            end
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
            obj.createOptimizer();
            obj.complianceHistory = obj.compliance0*obj.cost.getIterationHistory();
            obj.saveMonitoring();
            obj.saveDesign();
            J = obj.complianceHistory;
            fprintf('%s: J(1) = %.4g, max J = %.4g, J(end) = %.4g, %d iterations, %.1f min\n',obj.caseName,J(1),max(J),J(end),numel(J)-1,toc(tStart)/60);
            fprintf('Load times displacement = %.4f\n',2*J(end));
        end
        function plotFields(obj)
            file      = obj.getDesignFile();
            d         = load(file);
            toElement = @(nodal) mean(nodal(d.connec),2);
            direction = mod(atan2d(d.a,1-d.a)+45,90)-45;
            direction(d.rho < obj.rhoMinPlot) = NaN;
            fields    = {d.rho,'\rho',[0,1],'rho'; d.t,'t',[0,1],'t'; d.m1,'m_1',[0,1],'m1'; d.m2,'m_2',[0,1],'m2'; ...
                         d.a,'a',obj.computePlotLimits(d.a),'a'; d.s,'s',obj.computePlotLimits(d.s),'s'; d.r,'r',obj.computePlotLimits(d.r),'r'; ...
                         direction,'turn given by a (degrees)',[-45,45],'turn'};
            for k = 1:size(fields,1)
                plotFieldPatch(d.connec,d.coord,toElement(fields{k,1}),fields{k,2},fields{k,3});
                print(gcf,sprintf('%s_%s.png',obj.caseName,fields{k,4}),'-dpng','-r300');
            end
            plotDesignRhoBW(file,[obj.caseName,'_rho_bw.png']);
        end
        function plotCompliance(obj)
            J      = obj.loadComplianceHistory();
            result = struct('label',strrep(obj.caseName,'_',' '),'compliance',J(:),'final',J(end));
            plotComplianceHistories(result,[obj.caseName,'_compliance.png'],false,obj.volumeTarget);
        end
        function dehomogenizer = dehomogenize(obj,method,epsilon,elementsPerCell)
            if nargin < 4
                elementsPerCell = 16;
            end
            s.designFile      = obj.getDesignFile();
            s.epsilon         = epsilon;
            s.elementsPerCell = elementsPerCell;
            s.transformation  = TurnBoostStretchTransformation();
            s.parameterNames  = {'a','s','r'};
            switch method
                case 'simple'
                    dehomogenizer = LatticeDehomogenizer(s);
                case 'mapped'
                    dehomogenizer = MappedLatticeDehomogenizer(s);
                otherwise
                    error('TutorialLatticeTopOptParallelogram:UnknownMethod','Unknown method: %s',method);
            end
            fileName = sprintf('%s_dehomo_%s_eps%s.png',obj.caseName,method,strrep(num2str(epsilon),'.','p'));
            plotLatticeBW(dehomogenizer,false,fileName);
            fprintf('%s, epsilon = %g: volume fraction %.4f, design %.4f, representable %.4f\n',method,epsilon, ...
                dehomogenizer.computeVolumeFraction(),dehomogenizer.computeTargetVolumeFraction(),dehomogenizer.computeRepresentableVolumeFraction());
            if ismethod(dehomogenizer,'computeMapResidual')
                fprintf('   map residual %.4f\n',dehomogenizer.computeMapResidual());
            end
        end
        function err = checkGradients(obj,amplitude,h)
            if nargin < 2 || isempty(amplitude)
                amplitude = 0.02;
            end
            if nargin < 3 || isempty(h)
                h = 1e-5;
            end
            rng(1);
            x0     = obj.designVariable.fun.fValues;
            xBase  = x0 + amplitude*(rand(size(x0))-0.5);
            sizes  = cellfun(@(f) numel(f.fValues),obj.designVariable.fields);
            offset = [0,cumsum(sizes(:)')];
            [~,~,gJ,gG] = obj.evaluateAt(xBase);
            err    = zeros(numel(sizes),2);
            for i = 1:numel(sizes)
                d = zeros(size(x0));
                d(offset(i)+1:offset(i+1)) = rand(sizes(i),1) - 0.5;
                [Jp,Gp] = obj.evaluateAt(xBase + h*d);
                [Jm,Gm] = obj.evaluateAt(xBase - h*d);
                err(i,:) = [abs((Jp-Jm)/(2*h) - gJ'*d)/abs(gJ'*d),abs((Gp-Gm)/(2*h) - gG'*d)/abs(gG'*d)];
            end
            obj.evaluateAt(x0);
            disp(table(err(:,1),err(:,2),'RowNames',{'rho','t','a','s','r'},'VariableNames',{'compliance','volume'}))
        end
        function file = getDesignFile(obj)
            file = ['design_',obj.caseName,'.mat'];
        end
    end
    methods (Static, Access = private)
        function limits = computePlotLimits(values)
            limits = [min(values),max(values)];
            if limits(2) <= limits(1)
                limits = limits(1) + [-1,1];
            end
        end
    end
    methods (Access = private)
        function init(obj)
            close all;
            obj.caseName       = 'perle_parallelogram';
            obj.networkFile    = 'latticeParallelogramDensityNN_Adam_128x3_cholesky';
            obj.young          = 15;
            obj.domainSize     = [20,20];
            obj.divisions      = [80,80];
            obj.clampLength    = 10;
            obj.loadLength     = 1;
            obj.totalLoad      = -1;
            obj.volumeTarget   = 0.3;
            obj.mU             = 0.99;
            obj.rhoMin         = 1 - obj.mU^2;
            obj.rhoMax         = 0.99;
            obj.initialT       = 0.5;
            obj.aLimits        = [-4,5];
            obj.sLimits        = [-0.6,0.6];
            obj.rLimits        = [1/1.5,1.5];
            obj.initialDensity = 0.99;
            obj.initialA       = [0,1];
            obj.initialS       = 0;
            obj.initialR       = 1;
            obj.normalizationDensity = 0.99;
            obj.rhoMinPlot     = 0.05;
            obj.filterRadius   = [1,1,1,1,1];
            obj.etaStar        = 0.2;
            obj.delta          = 0.01;
            obj.tauMax         = 1000;
            obj.maxIter        = 1000;
        end
        function createMesh(obj)
            obj.mesh = TriangleMesh(obj.domainSize(1),obj.domainSize(2),obj.divisions(1),obj.divisions(2));
        end
        function createDesignVariable(obj)
            obj.designVariable = obj.createDesign(obj.initialDensity,true);
        end
        function design = createDesign(obj,density,plotting)
            rho         = min(obj.rhoMax,max(obj.rhoMin,density));
            sD.fields   = {obj.createUniformField(rho),obj.createUniformField(obj.initialT),obj.createInitialA(), ...
                           obj.createUniformField(obj.initialS),obj.createUniformField(obj.initialR)};
            sD.type     = 'MultiField';
            sD.plotting = plotting;
            design      = DesignVariable.create(sD);
        end
        function f = createUniformField(obj,value)
            s.fHandle = @(x) value*ones(size(x(1,:,:)));
            s.ndimf   = 1;
            s.mesh    = obj.mesh;
            f         = AnalyticalFunction(s).project('P1');
        end
        function f = createInitialA(obj)
            bottom    = obj.initialA(1);
            top       = obj.initialA(end);
            height    = obj.domainSize(2);
            s.fHandle = @(x) bottom + (top-bottom)*x(2,:,:)/height;
            s.ndimf   = 1;
            s.mesh    = obj.mesh;
            f         = AnalyticalFunction(s).project('P1');
        end
        function [J,G,gJ,gG] = evaluateAt(obj,x)
            obj.designVariable.update(x);
            obj.cost.computeFunctionAndGradient(obj.designVariable);
            obj.constraint.computeFunctionAndGradient(obj.designVariable);
            J  = obj.cost.value;
            G  = obj.constraint.value;
            gJ = obj.cost.gradient;
            gG = obj.constraint.gradient;
        end
        function applyChanges(obj,changes)
            names = fieldnames(changes);
            for i = 1:numel(names)
                obj.(names{i}) = changes.(names{i});
            end
        end
        function createFilters(obj)
            h           = obj.mesh.computeMeanCellSize();
            obj.filters = cell(1,numel(obj.filterRadius));
            for iField = 1:numel(obj.filterRadius)
                obj.filters{iField} = obj.createFilter(obj.filterRadius(iField)*h);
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
            s.parameterNames = {'rho','t','a','s','r'};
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
        function createCompliance(obj)
            s              = obj.createComplianceSettings();
            s.value0       = obj.compliance0;
            obj.compliance = ComplianceFunctional(s);
        end
        function computeComplianceScale(obj)
            design = obj.designVariable;
            if ~isempty(obj.normalizationDensity)
                design = obj.createDesign(obj.normalizationDensity,false);
            end
            s               = obj.createComplianceSettings();
            s.value0        = 1;
            physical        = ComplianceFunctional(s);
            obj.compliance0 = physical.computeFunctionAndGradient(design);
        end
        function createVolumeConstraint(obj)
            s.mesh             = obj.mesh;
            s.test             = LagrangianFunction.create(obj.mesh,1,'P1');
            s.volumeTarget     = obj.volumeTarget;
            s.volumeFieldIndex = 1;
            s.uMesh            = obj.createBaseDomain();
            obj.volume         = VolumeConstraint(s);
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
            obj.cost            = RecordingCost(Cost(s));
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
            limits = {[obj.rhoMin,obj.rhoMax],[0,1],obj.aLimits,obj.sLimits,obj.rLimits};
        end
        function createPrimalUpdater(obj)
            fields = obj.designVariable.obtainDomainFunction();
            limits = obj.createFieldLimits();
            s.lb   = [];
            s.ub   = [];
            for iField = 1:numel(fields)
                n    = numel(fields{iField}.fValues);
                s.lb = [s.lb; limits{iField}(1)*ones(n,1)];
                s.ub = [s.ub; limits{iField}(2)*ones(n,1)];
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
        function saveDesign(obj)
            fields        = obj.designVariable.fields;
            design.coord  = obj.mesh.coord;
            design.connec = obj.mesh.connec;
            design.rho    = obj.filters{1}.compute(fields{1},2).fValues;
            design.t      = obj.filters{2}.compute(fields{2},2).fValues;
            design.a      = obj.filters{3}.compute(fields{3},2).fValues;
            design.s      = obj.filters{4}.compute(fields{4},2).fValues;
            design.r      = obj.filters{5}.compute(fields{5},2).fValues;
            xiMin         = atan((1-design.rho)/obj.mU^2);
            xiMax         = atan(obj.mU^2./(1-design.rho));
            design.xi     = xiMin + design.t.*(xiMax-xiMin);
            design.m1     = sqrt((1-design.rho).*tan(design.xi));
            design.m2     = sqrt((1-design.rho)./tan(design.xi));
            design.mU     = obj.mU;
            design.compliance = obj.complianceHistory;
            save(obj.getDesignFile(),'-struct','design');
        end
        function saveMonitoring(obj)
            figs = findall(0,'Type','figure');
            for k = 1:numel(figs)
                print(figs(k),sprintf('%s_monitoring_fig%d.png',obj.caseName,figs(k).Number),'-dpng','-r200');
            end
        end
        function J = loadComplianceHistory(obj)
            if isempty(obj.complianceHistory)
                d = load(obj.getDesignFile(),'compliance');
                obj.complianceHistory = d.compliance;
            end
            J = obj.complianceHistory;
        end
    end
end