classdef OperatorNetworkTrainer < handle

    properties (Access = private)
        settings
    end

    methods (Access = public)

        function obj = OperatorNetworkTrainer(cParams)
            obj.settings = cParams;
        end

        function NN = train(obj)
            data    = obj.loadData();
            network = obj.createNetwork(data);
            t = tic;
            network.solve();
            time = toc(t);
            obj.checkConvergence(network, data);
            NN = obj.createNetworkStruct(network, data, time);
        end

    end

    methods (Access = public, Static)

        function Xful = buildModel(x,d)
            % Monomials of degree 1...d of the columns of x
            [N,n] = size(x);
            Xful  = [];
            for g = 1:d
                E = OperatorNetworkTrainer.computeExponents(n,g);
                for k = 1:size(E,1)
                    c = ones(N,1);
                    for j = 1:n
                        c = c .* x(:,j).^E(k,j);
                    end
                    Xful = [Xful c]; %#ok<AGROW>
                end
            end
        end

    end

    methods (Access = private)

        function data = loadData(obj)
            s                 = obj.settings;
            d.fileName        = s.fileName;
            d.xFeatures       = s.xFeatures;
            d.yFeatures       = s.yFeatures;
            d.testRatio       = s.testRatio;
            d.polynomialOrder = s.pol_deg;
            data = Data(d);
            data.Xtrain    = obj.buildModel(data.Xtrain, s.pol_deg);
            data.Xtest     = obj.buildModel(data.Xtest,  s.pol_deg);
            data.nFeatures = size(data.Xtrain,2);
        end

        function network = createNetwork(obj, data)
            p = obj.settings;
            s.data                         = data;
            s.networkParams.hiddenLayers   = p.hiddenLayers;
            s.networkParams.HUtype         = 'ReLU';
            s.networkParams.OUtype         = 'linear';
            s.optimizerParams.learningRate = p.learningRate;
            s.optimizerParams.maxEpochs    = p.maxEpochs;
            s.costParams.lambda            = p.lambda;
            s.costParams.costType          = 'L2';
            network = OptimizationProblemNN(s);
        end

        function checkConvergence(obj, network, data)
            if any(isnan(network.computeOutputValues(data.Xtrain)),'all')
                error('OperatorNetworkTrainer:diverged', ...
                    'The training with %s diverged. Reduce learningRate or pol_deg.', obj.settings.fileName);
            end
        end

        function NN = createNetworkStruct(obj, network, data, time)
            NN              = obj.settings;
            NN.network      = network;
            NN.nTrain       = size(data.Xtrain,1);
            NN.nTest        = size(data.Xtest,1);
            NN.MSETrain     = obj.computeMSE(network, data.Xtrain, data.Ytrain);
            NN.MSETest      = obj.computeMSE(network, data.Xtest,  data.Ytest);
            NN.trainingTime = time;
        end

    end

    methods (Access = private, Static)

        function E = computeExponents(n,g)
            % Exponents of the monomials of n variables and degree g
            if n == 1
                E = g;
                return
            end
            E = [];
            for k = 0:g
                S = OperatorNetworkTrainer.computeExponents(n-1,g-k);
                E = [E; k*ones(size(S,1),1) S]; %#ok<AGROW>
            end
        end

        function e = computeMSE(network, X, Y)
            e = NaN;                      % no samples (testRatio = 0)
            if ~isempty(X)
                e = mean((network.computeOutputValues(X) - Y).^2, 'all');
            end
        end

    end

end
