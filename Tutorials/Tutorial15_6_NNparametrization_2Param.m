classdef Tutorial15_6_NNparametrization_2Param < handle

    properties (GetAccess = public, SetAccess = private)
        trainingData
        EIFEoper
    end

    properties (Access = private)
        tFrame
        tCross
        directory
        outputFile
        ndim
        nelem
        bounds
        young
        poisson
        method
        coarseOrder
        netT
        netK
        meshSettings
        referenceMesh
        generatorInputs
    end

    methods (Access = public)

        function obj = Tutorial15_6_NNparametrization_2Param()
            close all
            obj.init()
            obj.createReferenceMesh();
            obj.createGeneratorInputs();
            obj.trainingData = obj.train();
            obj.EIFEoper     = obj.parametrize();
            obj.checkTrainingSamples();
            obj.plotCoarseStiffness(1,1);
        end

    end

    methods (Access = private)

        function init(obj)
            obj.tFrame     = linspace(0.1,0.45,5);
            obj.tCross     = linspace(0.1,0.6,5);

            % OUTPUT
            obj.directory  = fullfile('Tutorials','OfflineResults','NN','Lattice');
            obj.outputFile = fullfile(obj.directory,'parametrizedEIFEM_NN.mat');   % '' to not save

            % REFERENCE CELL MESH
            obj.ndim       = 2;
            obj.nelem      = [20 20];
            obj.bounds     = [2 2];

            % COARSE OPERATORS
            obj.young       = 1;
            obj.poisson     = 1/3;
            obj.method      = 'Multiscale';       % Multiscale / EIFEM (2nd condensation)
            obj.coarseOrder = 1;

            % NETWORK T: (tFrame,tCross,x,y) -> T at each node
            obj.netT.pol_deg      = 3;
            obj.netT.testRatio    = 20;
            obj.netT.hiddenLayers = [40 72 150 72];
            obj.netT.learningRate = 0.02;
            obj.netT.maxEpochs    = 500;
            obj.netT.lambda       = 0;

            % NETWORK Kcoarse: (tFrame,tCross) -> upper triangle of Kcoarse
            obj.netK.pol_deg      = 1;
            obj.netK.testRatio    = 20;
            obj.netK.hiddenLayers = [10 20 40 80 100 80 40];
            obj.netK.learningRate = 0.05;
            obj.netK.maxEpochs    = 50000;
            obj.netK.lambda       = 0;
        end

        function createReferenceMesh(obj)
            m.meshSource      = 'Generated';
            m.ndim            = obj.ndim;
            m.nelem           = obj.nelem;
            m.bounds          = obj.bounds;
            obj.meshSettings  = m;
            obj.referenceMesh = ReferenceCellMesh(m).create();
        end

        function createGeneratorInputs(obj)
            g.type        = 'CrossedSquare';
            g.length      = obj.bounds(1);
            g.xCoorCenter = obj.bounds(1)/2;
            g.yCoorCenter = obj.bounds(2)/2;

            s.mesh             = obj.referenceMesh;
            s.bounds           = obj.bounds;
            s.geometry         = g;
            s.inclusionType    = 'Weak';
            s.young            = obj.young;
            s.poisson          = obj.poisson;
            s.method           = obj.method;
            s.nSubdomains      = [5 5];          % Just for EIFEM
            s.domainIndices    = [3 3];          % Just for EIFEM
            s.basisType        = 'Continuous';
            s.coarseOrder      = obj.coarseOrder;
            s.dirac            = true;
            s.plotSolidMapping = false;
            obj.generatorInputs = s;
        end

        function data = train(obj)
            mu                = obj.createGrid(obj.tFrame,obj.tCross);
            s.cases           = obj.createCases(mu);
            s.parameterNames  = {'tFrame','tCross'};
            s.parameterValues = mu;
            s.meshSettings    = obj.meshSettings;
            s.directory       = obj.directory;
            s.saveMAT         = false;
            s.saveCSV         = true;            % the networks are trained from the CSV
            t                 = TrainingDataset(s);
            data              = t.compute();
            t.export(data);
        end

        function EIFEoper = parametrize(obj)
            s.directory  = obj.directory;
            s.mesh       = obj.referenceMesh;
            s.paramNames = {'tFrame','tCross'};
            s.netT       = obj.netT;
            s.netK       = obj.netK;
            s.outputFile = obj.outputFile;
            p            = NNParametrization(s);
            EIFEoper     = p.compute();
        end

        function mu = createGrid(~,tFrame,tCross)
            [X,Y] = meshgrid(tFrame,tCross);
            mu    = [X(:), Y(:)];
        end

        function cases = createCases(obj,mu)
            cases = cell(size(mu,1),1);
            for k = 1:size(mu,1)
                s                 = obj.generatorInputs;
                s.geometry.tFrame = mu(k,1);
                s.geometry.tCross = mu(k,2);
                cases{k}          = s;
            end
        end

        function checkTrainingSamples(obj)
            mid     = @(v) (v(1:end-1) + v(2:end))/2;
            muTrain = obj.createGrid(obj.tFrame,obj.tCross);
            muTest  = obj.createGrid(mid(obj.tFrame),mid(obj.tCross));
            cases   = obj.createCases(muTest);
            test    = cellfun(@(s) CoarseOperatorGenerator(s).compute(), cases, 'UniformOutput', false);

            [errT.train,errK.train] = obj.computeErrors(muTrain, obj.trainingData);
            [errT.test, errK.test]  = obj.computeErrors(muTest, test);
            fprintf('Max relative error at the training samples: Kcoarse %.2e, T %.2e\n', max(errK.train), max(errT.train));
            fprintf('Max relative error at the unseen samples:   Kcoarse %.2e, T %.2e\n', max(errK.test), max(errT.test));
            obj.plotErrors(1:size(muTrain,1), 1:size(muTest,1), errT, errK, 'sample')
        end

        function [errT,errK] = computeErrors(obj,mu,data)
            E    = obj.EIFEoper;
            errT = zeros(numel(data),1);
            errK = zeros(numel(data),1);
            for k = 1:numel(data)
                d       = data{k};
                errT(k) = norm(E.T(mu(k,:),obj.referenceMesh)-d.T,'fro')/norm(d.T,'fro');
                errK(k) = norm(E.Kcoarse(mu(k,:))-d.Kcoarse,'fro')/norm(d.Kcoarse,'fro');
            end
        end

        function plotErrors(~,xTrain,xTest,errT,errK,xName)
            figure('Position',[572 507 978 371])
            tiledlayout(1,2)
            err   = {errT, errK};
            names = {'T','K_{coarse}'};
            for i = 1:2
                nexttile
                plot(xTrain,err{i}.train,'-o',xTest,err{i}.test,'-s','LineWidth',1.5)
                legend({'Training','Test'},'Location','best')
                title(sprintf('%s error vs %s',names{i},xName))
                xlabel(xName)
                ylabel('relative error')
                grid on
            end
        end

        function plotCoarseStiffness(obj,i,j)
            E     = obj.EIFEoper;
            n     = 40;
            [X,Y] = meshgrid(linspace(E.paramMin(1),E.paramMax(1),n), ...
                             linspace(E.paramMin(2),E.paramMax(2),n));
            K     = E.Kcoarse([X(:), Y(:)]);
            Z     = reshape(K(i,j,:), n, n);

            mu = obj.createGrid(obj.tFrame,obj.tCross);
            Kt = cellfun(@(d) d.Kcoarse(i,j), obj.trainingData);

            figure
            surf(X,Y,Z,'EdgeColor','none','FaceAlpha',0.8)
            hold on
            scatter3(mu(:,1),mu(:,2),Kt,40,'k','filled')
            xlabel(E.paramNames{1}); ylabel(E.paramNames{2});
            zlabel(sprintf('K_{coarse}(%d,%d)',i,j));
            legend('Parametrization','Training samples','Location','best')
            title('Coarse stiffness entry over the parameter space')
            colorbar
        end

    end

end
