classdef NNParametrization < handle

    properties (Access = private)
        directory
        mesh
        paramNames
        netT
        netK
        outputFile
        T_NN
        K_NN
    end

    methods (Access = public)

        function obj = NNParametrization(cParams)
            obj.init(cParams);
        end

        function EIFEoper = compute(obj)
            obj.T_NN = obj.trainNetworkT();
            obj.K_NN = obj.trainNetworkK();

            EIFEoper.T          = @(mu,mesh) obj.computeT(mu,mesh);
            EIFEoper.Kcoarse    = @(mu) obj.computeKcoarse(mu);
            EIFEoper.networks   = struct('T',obj.T_NN,'Kcoarse',obj.K_NN);
            EIFEoper.paramNames = obj.paramNames;
            params              = obj.readParameters();
            EIFEoper.paramMin   = min(params,[],1)';
            EIFEoper.paramMax   = max(params,[],1)';

            if ~isempty(obj.outputFile)
                save(obj.outputFile, 'EIFEoper');
            end
        end

        function T = computeT(obj, mu, mesh)
            % mu = [nCells x nParam] -> T(:,:,i) of cell i at the nodes of mesh
            for i = size(mu,1):-1:1
                T(:,:,i) = obj.computeCellT(mu(i,:), mesh);
            end
        end

        function K = computeKcoarse(obj, mu)
            % mu = [nCells x nParam] -> K(:,:,i) of cell i
            for i = size(mu,1):-1:1
                K(:,:,i) = obj.computeCellKcoarse(mu(i,:));
            end
        end

    end

    methods (Access = private)

        function init(obj, cParams)
            obj.directory  = cParams.directory;
            obj.mesh       = cParams.mesh;
            obj.paramNames = cParams.paramNames;
            obj.netT       = cParams.netT;
            obj.netK       = cParams.netK;
            obj.outputFile = '';
            if isfield(cParams,'outputFile'), obj.outputFile = cParams.outputFile; end
        end

        function NN = trainNetworkT(obj)
            % DataT.csv: mu, x, y | Tx1 Ty1 Tx2 Ty2 ...
            nInputs = numel(obj.paramNames) + obj.mesh.ndim;
            NN      = obj.trainNetwork(obj.netT, 'DataT.csv', nInputs);
        end

        function NN = trainNetworkK(obj)
            % DataK.csv: mu | upper triangle of Kcoarse, row by row
            nInputs = numel(obj.paramNames);
            NN      = obj.trainNetwork(obj.netK, 'DataK.csv', nInputs);
        end

        function NN = trainNetwork(obj, s, csvName, nInputs)
            s.fileName  = fullfile(obj.directory, csvName);
            nColumns    = size(readmatrix(s.fileName), 2);
            s.xFeatures = 1:nInputs;
            s.yFeatures = nInputs+1:nColumns;
            NN          = OperatorNetworkTrainer(s).train();
        end

        function params = readParameters(obj)
            data   = readmatrix(fullfile(obj.directory, 'DataK.csv'));
            params = data(:, 1:numel(obj.paramNames));
        end

        function T = computeCellT(obj, mu, mesh)
            coord   = mesh.coord;
            ndim    = mesh.ndim;
            nPoints = size(coord,1);
            T_all   = obj.evaluate(obj.T_NN, [repmat(mu,nPoints,1), coord]);
            nModes  = size(T_all,2)/ndim;
            T_tmp   = reshape(T_all.', ndim, nModes, nPoints);
            T       = reshape(permute(T_tmp,[1 3 2]), ndim*nPoints, nModes);
        end

        function K = computeCellKcoarse(obj, mu)
            K_row  = obj.evaluate(obj.K_NN, mu);
            nModes = (sqrt(8*numel(K_row) + 1) - 1)/2;
            K_sup  = zeros(nModes);
            idx    = 1;
            for n = 1:nModes
                for m = n:nModes
                    K_sup(n,m) = K_row(idx);
                    idx = idx + 1;
                end
            end
            K = K_sup + triu(K_sup,1).';
        end

    end

    methods (Access = private, Static)

        function y = evaluate(NN, x)
            X = OperatorNetworkTrainer.buildModel(x, NN.pol_deg);
            y = NN.network.computeOutputValues(X);
        end

    end

end
