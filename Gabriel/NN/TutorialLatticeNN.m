classdef TutorialLatticeNN < handle

    properties (Access = public)
        surrogate
        report
    end

    properties (Access = private)
        datasetFile
        inputNames
        outputFile
        dataFile
        testRatio
        seed
        hiddenLayers
        HUtype
        OUtype
        stepType
        learningRate
        maxEpochs
        fvStop
        lambda
    end

    properties (Access = private)
        data
        problemNN
    end

    methods (Access = public)

        function obj = TutorialLatticeNN(changes)
            obj.init();
            if nargin > 0
                obj.applyChanges(changes);
            end
            obj.createFileNames();
            obj.createDataFile();
            obj.createData();
            obj.createProblem();
            obj.train();
            obj.createSurrogate();
            obj.computeReport();
            obj.saveSurrogate();
        end

        function err = checkGradient(obj,nPoints,h)
            X      = obj.data.Xtest(1:nPoints,:);
            [~,dY] = obj.surrogate.computeOutputValuesAndGradient(X);
            err    = zeros(numel(obj.inputNames),1);
            for i = 1:numel(obj.inputNames)
                d         = zeros(size(X));
                d(:,i)    = h;
                numerical = (obj.surrogate.computeOutputValues(X+d) - obj.surrogate.computeOutputValues(X-d))/(2*h);
                analytical = reshape(dY(i,:,:),6,[])';
                err(i)    = norm(numerical - analytical,'fro')/norm(numerical,'fro');
            end
            disp(table(err,'RowNames',obj.inputNames,'VariableNames',{'gradientError'}))
        end

    end

    methods (Access = private)

        function init(obj)
            close all;
            obj.datasetFile  = 'datasetLatticeA.mat';
            obj.inputNames   = {'m1','m2','a'};
            obj.testRatio    = 15;
            obj.seed         = 1;
            obj.hiddenLayers = [64,64,64];
            obj.HUtype       = 'tanh';
            obj.OUtype       = 'linear';
            obj.stepType     = 'Adam';
            obj.learningRate = 1e-3;
            obj.maxEpochs    = 30000;
            obj.fvStop       = 0;
            obj.lambda       = 0;
        end

        function applyChanges(obj,changes)
            names = fieldnames(changes);
            for i = 1:numel(names)
                obj.(names{i}) = changes.(names{i});
            end
        end

        function createFileNames(obj)
            name = strjoin(obj.inputNames,'_');
            if isempty(obj.outputFile)
                obj.outputFile = ['latticeNN_',name,'.mat'];
            end
            obj.dataFile = ['latticeNNData_',name,'.mat'];
        end

        function createDataFile(obj)
            d    = load(obj.datasetFile);
            X    = obj.readInputs(d);
            C    = obj.readComponents(d.Chomog);
            rho  = obj.readVariable(d,'rho');
            Z    = LatticeCholeskySurrogate.computeFactors(C,rho);
            data = [X,Z];
            obj.checkFinite(data);
            save(obj.dataFile,'data');
            fprintf('%d samples, inputs (%s), saved in %s\n',size(data,1),strjoin(obj.inputNames,', '),obj.dataFile);
        end

        function checkFinite(obj,data)
            names = [obj.inputNames,{'Z1','Z2','Z3','Z4','Z5','Z6'}];
            bad   = ~all(isfinite(data),1);
            if any(bad)
                error('TutorialLatticeNN:NonFiniteData','Non-finite values in: %s',strjoin(names(bad),', '));
            end
        end

        function X = readInputs(obj,d)
            nInputs = numel(obj.inputNames);
            X = zeros(numel(d.Chomog)/16,nInputs);
            for i = 1:nInputs
                X(:,i) = obj.readVariable(d,obj.inputNames{i});
            end
        end

        function v = readVariable(obj,d,name)
            orientation = obj.inputNames{end};
            values      = d.(['param',upper(orientation(1)),orientation(2:end)]);
            nOrient     = numel(values);
            [m1,m2,o]   = ndgrid(d.paramM1,d.paramM2,values);
            switch name
                case 'm1'
                    v = m1(:);
                case 'm2'
                    v = m2(:);
                case 'rho'
                    v = reshape(repmat(d.rho,1,1,nOrient),[],1);
                case 'xiBar'
                    v = reshape(repmat(d.xiBar,1,1,nOrient),[],1);
                case orientation
                    v = o(:);
            end
        end

        function C = readComponents(~,Chomog)
            index = [sub2ind([2,2,2,2],1,1,1,1), ...
                     sub2ind([2,2,2,2],2,2,2,2), ...
                     sub2ind([2,2,2,2],1,1,2,2), ...
                     sub2ind([2,2,2,2],1,1,1,2), ...
                     sub2ind([2,2,2,2],2,2,1,2), ...
                     sub2ind([2,2,2,2],1,2,1,2)];
            C = reshape(Chomog,16,[]);
            C = C(index,:)';
        end

        function createData(obj)
            nInputs = numel(obj.inputNames);
            rng(obj.seed);
            s.fileName        = obj.dataFile;
            s.testRatio       = obj.testRatio;
            s.polynomialOrder = 1;
            s.xFeatures       = 1:nInputs;
            s.yFeatures       = nInputs + (1:6);
            obj.data          = Data(s);
        end

        function createProblem(obj)
            p.data                         = obj.data;
            p.networkParams.hiddenLayers   = obj.hiddenLayers;
            p.networkParams.HUtype         = obj.HUtype;
            p.networkParams.OUtype         = obj.OUtype;
            p.optimizerParams.learningRate = obj.learningRate;
            p.optimizerParams.maxEpochs    = obj.maxEpochs;
            p.optimizerParams.stepType     = obj.stepType;
            p.optimizerParams.fvStop       = obj.fvStop;
            p.costParams.costType          = 'L2';
            p.costParams.lambda            = obj.lambda;
            obj.problemNN                  = OptimizationProblemNN(p);
        end

        function train(obj)
            obj.problemNN.solve();
            obj.problemNN.plotCostFnc();
        end

        function createSurrogate(obj)
            s.network      = obj.problemNN;
            s.inputNames   = obj.inputNames;
            obj.surrogate  = LatticeCholeskySurrogate(s);
        end

        function computeReport(obj)
            obj.report.train = obj.computeError(obj.data.Xtrain,obj.data.Ytrain);
            obj.report.test  = obj.computeError(obj.data.Xtest,obj.data.Ytest);
            names = {'C1111','C2222','C1122','C1112','C2212','C1212','global'};
            train = [obj.report.train.components';obj.report.train.global];
            test  = [obj.report.test.components';obj.report.test.global];
            disp(table(train,test,'RowNames',names))
        end

        function e = computeError(obj,X,Z)
            Ytrue        = obj.surrogate.computeComponents(X,Z);
            Ypred        = obj.surrogate.computeOutputValues(X);
            e.components = vecnorm(Ypred - Ytrue)./vecnorm(Ytrue);
            e.global     = norm(Ypred - Ytrue,'fro')/norm(Ytrue,'fro');
        end

        function saveSurrogate(obj)
            surrogate      = obj.surrogate;
            parameterNames = obj.inputNames;
            report         = obj.report;
            save(obj.outputFile,'surrogate','parameterNames','report');
            fprintf('Saved %s\n',obj.outputFile);
        end

    end

end