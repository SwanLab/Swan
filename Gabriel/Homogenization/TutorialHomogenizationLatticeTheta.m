classdef TutorialHomogenizationLatticeTheta < handle

    properties (Access = public)

        paramM1
        paramM2
        paramTheta
        rho
        xiBar
        Chomog
        volFrac

    end

    properties (Access = private)

        E
        nu
        meshN
        holeType
        pnorm
        mU
        nStepsM
        nStepsTheta
        maxParamTheta
        monitoring

    end

    properties (Access = private)

        referenceMesh
        baseMesh
        masterSlave
        test
        transformation

    end

    methods (Access = public)

        function obj = TutorialHomogenizationLatticeTheta(changes)

            obj.init();
            if nargin > 0
                obj.applyChanges(changes);
            end
            obj.defineReferenceMesh();
            obj.computeParams();
            obj.computeShapeVariables();
            obj.compute();

        end

        function plotMicrostructures(obj,m1,m2,thetaValues)

            for i = 1:length(thetaValues)

                theta = thetaValues(i);

                T = obj.computeTransformation(theta);

                obj.defineMesh(T);

                dens = obj.createDensity([m1,m2]);

                figure
                dens.plot
                shading interp
                colormap(flipud(pink))
                axis equal
                title(sprintf('\\theta = %.1f deg, m_1 = %.2f, m_2 = %.2f, det T = %.4f',rad2deg(theta),m1,m2,det(T)))

            end

        end

        function saveDataset(obj,fileName)

            d.paramM1 = obj.paramM1;
            d.paramM2 = obj.paramM2;
            d.paramTheta  = obj.paramTheta;
            d.rho     = obj.rho;
            d.xiBar   = obj.xiBar;
            d.Chomog  = obj.Chomog;
            d.volFrac = obj.volFrac;
            d.mU      = obj.mU;

            save(fileName,'-struct','d');

        end

    end

    methods (Access = private)

        function init(obj)

            obj.E          = 1;
            obj.nu         = 1/3;
            obj.meshN      = 80;
            obj.holeType   = 'Rectangle';
            obj.pnorm      = 'Inf';
            obj.mU         = 0.99;
            obj.nStepsM    = 20;
            obj.nStepsTheta    = 17;
            obj.maxParamTheta  = pi/4;
            obj.monitoring = false;

        end

        function applyChanges(obj,changes)

            names = fieldnames(changes);

            for i = 1:numel(names)

                obj.(names{i}) = changes.(names{i});

            end

        end

        function computeParams(obj)

            obj.paramM1 = linspace(0,obj.mU,obj.nStepsM);
            obj.paramM2 = linspace(0,obj.mU,obj.nStepsM);
            obj.paramTheta  = linspace(-obj.maxParamTheta,obj.maxParamTheta,obj.nStepsTheta);

        end

        function computeShapeVariables(obj)

            [m1,m2] = ndgrid(obj.paramM1,obj.paramM2);

            obj.rho = 1 - m1.*m2;

            chi    = atan2(m1,m2);
            chiMin = atan((1-obj.rho)/obj.mU^2);
            chiMax = atan(obj.mU^2./(1-obj.rho));

            obj.xiBar = (chi - chiMin)./(chiMax - chiMin);

            obj.xiBar(abs(chiMax - chiMin) < 1e-12) = 0.5;

        end

        function T = computeTransformation(obj,theta)

            T = [cos(theta),-sin(theta);sin(theta),cos(theta)];

        end

        function compute(obj)

            nM1 = length(obj.paramM1);
            nM2 = length(obj.paramM2);
            nTheta  = length(obj.paramTheta);

            mat  = zeros(2,2,2,2,nM1,nM2,nTheta);
            volF = zeros(nM1,nM2,nTheta);

            for iTheta = 1:nTheta

                theta = obj.paramTheta(iTheta);

                T = obj.computeTransformation(theta);

                obj.defineMesh(T);

                C = obj.createDensityMaterial();

                tStart = tic;

                for i1 = 1:nM1

                    for i2 = 1:nM2

                        hole = [obj.paramM1(i1),obj.paramM2(i2)];

                        dens = obj.createDensity(hole);

                        mat(:,:,:,:,i1,i2,iTheta) = obj.solveElasticMicroProblem(C,dens);

                        volF(i1,i2,iTheta) = obj.computeMaterialDensity(dens);

                    end

                end

                fprintf('theta = %7.2f deg | det(T) = %.8f | %d cells | %.1f s\n',rad2deg(theta),det(T),nM1*nM2,toc(tStart));

            end

            obj.Chomog  = mat;
            obj.volFrac = volF;

            fprintf('Largest difference between measured density and 1 - m1*m2: %.3e\n',max(abs(volF - obj.rho),[],'all'));

        end

        function defineReferenceMesh(obj)

            s.c        = [1,1];
            s.theta    = [0,90];
            s.divUnit  = obj.meshN;
            s.filename = '';

            MC = MeshCreator(s);
            MC.computeMeshNodes();

            s.coord  = MC.coord;
            s.connec = MC.connec;

            obj.referenceMesh = Mesh.create(s);
            obj.masterSlave   = MC.masterSlaveIndex;

        end

        function defineMesh(obj,T)

            obj.transformation = T;

            s.coord  = (T*obj.referenceMesh.coord')';
            s.connec = obj.referenceMesh.connec;

            obj.baseMesh = Mesh.create(s);
            obj.test     = LagrangianFunction.create(obj.baseMesh,1,'P1');

        end

        function dens = createDensity(obj,hole)

            if prod(hole) == 0

                dens = copy(obj.test);

                dens.setFValues(ones(obj.baseMesh.nnodes,1));

            else

                dens = obj.createDensityLevelSet(hole);

            end

        end

        function lsf = createDensityLevelSet(obj,hole)

            ls = obj.computeLevelSet(hole);

            sUm.backgroundMesh = obj.baseMesh;
            sUm.boundaryMesh   = obj.baseMesh.createBoundaryMesh;

            uMesh = UnfittedMesh(sUm);

            uMesh.compute(ls);

            ls = CharacteristicFunction.create(uMesh);

            s.trial = obj.test;
            s.mesh  = obj.baseMesh;

            f = FilterLump(s);

            lsf = f.compute(ls,2);

        end

        function ls = computeLevelSet(obj,hole)

            gPar.type        = obj.holeType;
            gPar.pnorm       = obj.pnorm;
            gPar.xCoorCenter = 0.5;
            gPar.yCoorCenter = 0.5;
            gPar.xSide       = hole(1);
            gPar.ySide       = hole(2);

            g = GeometricalFunction(gPar);

            phiFun = g.computeLevelSetFunction(obj.referenceMesh);

            ls = -phiFun.fValues;

        end

        function rho = computeMaterialDensity(obj,dens)

            volume = obj.baseMesh.computeVolume();

            materialVolume = Integrator.compute(dens,obj.baseMesh,2);

            rho = materialVolume/volume;

        end

        function mu = computeMu(obj,E,nu)

            mu = E./(2*(1+nu));

        end

        function kappa = computeKappa(obj,E,nu,N)

            kappa = E./(N*(1-(N-1)*nu));

        end

        function C = createDensityMaterial(obj)

            N = obj.baseMesh.ndim;

            muA    = obj.computeMu(1e-6*obj.E,obj.nu);
            kappaA = obj.computeKappa(1e-6*obj.E,obj.nu,N);

            muB    = obj.computeMu(obj.E,obj.nu);
            kappaB = obj.computeKappa(obj.E,obj.nu,N);

            mu = @(rho) SimpAllInterpolator.computeMu(muA,muB,kappaA,kappaB,rho,N);

            mu = @(rho) Expand(mu(rho),4);

            kappa = @(rho) SimpAllInterpolator.computeKappa(muA,muB,kappaA,kappaB,rho,N);

            kappa = @(rho) Expand(kappa(rho),4);

            lambda = @(rho) kappa(rho) - (2/N)*mu(rho);

            I = ConstantFunction.create(eye4D(N),obj.baseMesh);

            IxI = ConstantFunction.create(kronEye(N),obj.baseMesh);

            C = @(rho) 2*mu(rho).*I + lambda(rho).*IxI;

        end

        function matHomog = solveElasticMicroProblem(obj,C,dens)

            if obj.monitoring == true

                close all

                dens.plot

                shading interp

                colormap(flipud(pink))

                drawnow

            end

            s.mesh = obj.baseMesh;

            s.material = [];

            s.scale = 'MICRO';

            s.dim = '2D';

            s.boundaryConditions = obj.createBoundaryConditions(obj.baseMesh);

            s.solverCase = DirectSolver();

            s.solverType = 'REDUCED';

            s.solverMode = 'FLUC';

            fem = ElasticProblemMicro(s);

            fem.updateMaterial(C(dens));

            fem.solve();

            totVol = obj.baseMesh.computeVolume();

            matHomog = fem.Chomog/totVol;

        end

        function bc = createBoundaryConditions(obj,mesh)

            corners = (obj.transformation*[0,1,0,1;0,0,1,1])';

            tol = 1e-10;

            isCorner = @(coor) any(abs(coor(:,1) - corners(:,1)') < tol & ...
                                   abs(coor(:,2) - corners(:,2)') < tol,2);

            sDir{1}.domain = @(coor) isCorner(coor);

            sDir{1}.direction = [1,2];

            sDir{1}.value = 0;

            dirichletFun = [];

            for i = 1:numel(sDir)

                dir = DirichletCondition(mesh,sDir{i});

                dirichletFun = [dirichletFun,dir];

            end

            s.dirichletFun = dirichletFun;

            s.pointloadFun = [];

            s.periodicFun = 1;

            s.masterSlave = obj.masterSlave;

            s.mesh = mesh;

            bc = BoundaryConditions(s);

        end

    end

end