classdef Tutorial14_4_EIFEMparametrization < handle
    % Parametrized EIFEM operator of a framed X-lattice cell with two
    % parameters, mu = [tFrame, h] (frame thickness, bar width).
    %
    %  1. Offline training: for every (tFrame, h) on a grid, train the EIFE
    %     operator of the cell (LatticeTraining2param).
    %  2. Parametrization: compress the training samples with DEIM and fit
    %     the DEIM coefficients with a tensor-product Lagrange polynomial in
    %     mu (EIFEMParametrization). The result gives Kcoarse(mu), T(mu),
    %     Tdef(mu), Trb(mu) and their gradients for any mu in the range.
    %  3. Check the parametrized operator at the training samples and plot
    %     one entry of Kcoarse(mu).
    %
    %   t = Tutorial14_4_EIFEMparametrization();
    %   K = t.EIFEoper.Kcoarse([0.2 0.15]);    % mu = [nPts x nParam]

    properties (GetAccess = public, SetAccess = private)
        trainingData
        EIFEoper
    end

    properties (Access = private)
        tFrame
        h
        interpolator
        outputFile
    end

    methods (Access = public)

        function obj = Tutorial14_4_EIFEMparametrization()
            close all
            obj.init()
            obj.trainingData = obj.train();
            obj.EIFEoper     = obj.parametrize(obj.trainingData);
            obj.checkTrainingSamples();
            obj.plotCoarseStiffness(1,1);
        end

    end

    methods (Access = private)

        function init(obj)
            % 5 x 5 grid, polynomial of degree 4 (needs >= 5 values per parameter).
            % For the full study use 0.06:0.025:0.4 for both and degree 8.
            obj.tFrame              = linspace(0.06,0.4,5);
            obj.h                   = linspace(0.06,0.4,5);
            obj.interpolator.type   = 'Polynomial';
            obj.interpolator.degree = 4;
            obj.outputFile          = '';   % e.g. './parametrizedEIFEM_2paramsFrame.mat' to save
        end

        function data = train(obj)
            s.tFrame = obj.tFrame;
            s.h      = obj.h;
            t        = LatticeTraining2param(s);
            data     = t.compute();
        end

        function EIFEoper = parametrize(obj,data)
            s.data         = data;
            s.interpolator = obj.interpolator;
            s.outputFile   = obj.outputFile;
            p            = EIFEMParametrization(s);
            EIFEoper     = p.compute();
        end

        function checkTrainingSamples(obj)
            E    = obj.EIFEoper;
            errK = 0;
            errT = 0;
            for k = 1:numel(obj.trainingData)
                d    = obj.trainingData(k);
                mu   = d.params;
                errK = max(errK, norm(E.Kcoarse(mu)-d.Kcoarse,'fro')/norm(d.Kcoarse,'fro'));
                errT = max(errT, norm(E.T(mu)-d.T,'fro')/norm(d.T,'fro'));
            end
            fprintf('Parametrized EIFE operator: %d samples, %s interpolator in (%s)\n', ...
                numel(obj.trainingData), obj.interpolator.type, strjoin(E.paramNames,', '));
            fprintf('  Max relative error at the training samples: Kcoarse %.2e, T %.2e\n', errK, errT);
        end

        function plotCoarseStiffness(obj,i,j)
            E = obj.EIFEoper;
            n = 40;
            [X,Y] = meshgrid(linspace(E.paramMin(1),E.paramMax(1),n), ...
                             linspace(E.paramMin(2),E.paramMax(2),n));
            K = E.Kcoarse([X(:), Y(:)]);
            Z = reshape(K(i,j,:), n, n);

            mu = vertcat(obj.trainingData.params);
            Kt = arrayfun(@(d) d.Kcoarse(i,j), obj.trainingData);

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
