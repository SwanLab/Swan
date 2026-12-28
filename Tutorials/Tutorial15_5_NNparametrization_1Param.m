classdef Tutorial15_5_NNparametrization_1Param < handle

    properties (GetAccess = public, SetAccess = private)
        trainingData
        EIFEoper
    end

    properties (Access = private)
        radius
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

        function obj = Tutorial15_5_NNparametrization_1Param()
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
            % PARAMETER
            obj.radius     = 0.1:0.05:0.8;

            % OUTPUT
            obj.directory  = fullfile('Tutorials','OfflineResults','NN');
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

            % NETWORK
            obj.netT.pol_deg      = 3;
            obj.netT.testRatio    = 30;
            obj.netT.hiddenLayers = [40 72 150 72];
            obj.netT.learningRate = 0.05;
            obj.netT.maxEpochs    = 500;
            obj.netT.lambda       = 0;
            
            obj.netK.pol_deg      = 1;
            obj.netK.testRatio    = 30;
            obj.netK.hiddenLayers = [10 20 40 80 100 80 40];
            obj.netK.learningRate = 0.1;
            obj.netK.maxEpochs    = 50000;
            obj.netK.lambda       = 0;
        end

        function createReferenceMesh(obj)
            m.meshSource      = 'Generated';
            m.ndim            = obj.ndim;
            m.nelem           = obj.nelem;
            m.bounds          = obj.bounds;
            obj.meshSettings  = m;
            refMesh           = ReferenceCellMesh(m);
            obj.referenceMesh = refMesh.create();
        end

        function createGeneratorInputs(obj)
            g.type        = 'CircleInclusion';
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
            mu                = obj.radius(:);
            s.cases           = obj.createCases(mu);
            s.parameterNames  = {'radius'};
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
            s.paramNames = {'radius'};
            s.netT       = obj.netT;
            s.netK       = obj.netK;
            s.outputFile = obj.outputFile;
            p            = NNParametrization(s);
            EIFEoper     = p.compute();
        end

        function cases = createCases(obj,mu)
            cases = cell(size(mu,1),1);
            for k = 1:size(mu,1)
                s                 = obj.generatorInputs;
                s.geometry.radius = mu(k);
                cases{k}          = s;
            end
        end

        function checkTrainingSamples(obj)
            muTrain = obj.radius(:);
            muTest  = (muTrain(1:end-1) + muTrain(2:end))/2;
            cases   = obj.createCases(muTest);
            test    = cellfun(@(s) CoarseOperatorGenerator(s).compute(), cases, 'UniformOutput', false);

            [errT.train,errK.train] = obj.computeErrors(muTrain, obj.trainingData);
            [errT.test, errK.test]  = obj.computeErrors(muTest, test);
            fprintf('Max relative error at the training samples: Kcoarse %.2e, T %.2e\n', max(errK.train), max(errT.train));
            fprintf('Max relative error at the unseen samples:   Kcoarse %.2e, T %.2e\n', max(errK.test), max(errT.test));
            obj.plotErrors(muTrain, muTest, errT, errK, 'radius')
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
            E  = obj.EIFEoper;
            r  = linspace(E.paramMin,E.paramMax,100)';
            K  = E.Kcoarse(r);
            Kt = cellfun(@(d) d.Kcoarse(i,j), obj.trainingData);

            figure
            plot(r,squeeze(K(i,j,:)),'LineWidth',1.5)
            hold on
            scatter(obj.radius,Kt,40,'k','filled')
            xlabel(E.paramNames{1});
            ylabel(sprintf('K_{coarse}(%d,%d)',i,j));
            legend('Parametrization','Training samples','Location','best')
            title('Coarse stiffness entry over the parameter space')
            grid on
        end

    end

end
