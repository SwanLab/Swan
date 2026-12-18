classdef EIFEMParametrization < handle
    % Builds a parametrized EIFE operator from offline training samples.
    % Each sample is an EIFEoper struct with the training parameters as a
    % vector, EIFEoper.params = [mu_1 ... mu_d], so any number of
    % parameters works. The samples are given either in memory or as files:
    %
    %   s.data       = data;                  % struct array, e.g. LatticeTraining2param.compute()
    %   s.folder     = './EPFL/dataLattice';  % or: folder of data_*.mat files (e.g. LatticeTraining)
    %   s.interpolator = struct('type','Polynomial','degree',8);  % optional (default)
    %   s.outputFile = './EPFL/parametrizedEIFEMLagrange_2paramsFrame.mat';  % optional
    %   p = EIFEMParametrization(s);
    %   EIFEoper = p.compute();
    %
    % The result has function handles of mu = [nPts x nParam] (one column
    % per parameter, one row per evaluation point):
    %   Kcoarse, T (alias U), Tdef, Trb      -> [nRow x nCol x nPts]
    %   dKcoarse, dU, dUdef, dUrb            -> [nRow x nCol x nParam x nPts]
    % plus paramNames, paramMin, paramMax and the ParametrizedField objects.

    properties (Access = private)
        samples
        files
        interpolator
        outputFile
    end

    methods (Access = public)

        function obj = EIFEMParametrization(cParams)
            obj.init(cParams);
        end

        function EIFEoper = compute(obj)
            data = obj.collectTrainingData();

            fK  = obj.createField(data.Kcoarse, data.shape.Kcoarse, data.params);
            fT  = obj.createField(data.T,       data.shape.T,       data.params);
            fTd = obj.createField(data.Tdef,    data.shape.T,       data.params);
            fTr = obj.createField(data.Trb,     data.shape.T,       data.params);

            EIFEoper.Kcoarse  = @(mu) fK.evaluate(mu);
            EIFEoper.T        = @(mu) fT.evaluate(mu);
            EIFEoper.U        = EIFEoper.T;
            EIFEoper.Tdef     = @(mu) fTd.evaluate(mu);
            EIFEoper.Trb      = @(mu) fTr.evaluate(mu);
            EIFEoper.dKcoarse = @(mu) fK.evaluateGradient(mu);
            EIFEoper.dU       = @(mu) fT.evaluateGradient(mu);
            EIFEoper.dUdef    = @(mu) fTd.evaluateGradient(mu);
            EIFEoper.dUrb     = @(mu) fTr.evaluateGradient(mu);

            EIFEoper.deim       = fT.deim;
            EIFEoper.fields     = struct('Kcoarse',fK,'T',fT,'Tdef',fTd,'Trb',fTr);
            EIFEoper.paramNames = data.paramNames;
            EIFEoper.paramMin   = fT.paramMin;
            EIFEoper.paramMax   = fT.paramMax;
            EIFEoper.params     = data.params;

            if ~isempty(obj.outputFile)
                save(obj.outputFile, 'EIFEoper');
            end
        end

    end

    methods (Access = private)

        function init(obj, cParams)
            obj.interpolator = struct('type','Polynomial','degree',8);
            obj.outputFile   = '';
            if isfield(cParams,'interpolator'), obj.interpolator = cParams.interpolator; end
            if isfield(cParams,'outputFile'), obj.outputFile = cParams.outputFile; end
            if isfield(cParams,'data')
                obj.samples = cParams.data;
            elseif isfield(cParams,'folder')
                pattern = 'data_*.mat';
                if isfield(cParams,'filePattern'), pattern = cParams.filePattern; end
                obj.files = dir(fullfile(cParams.folder, pattern));
                if isempty(obj.files)
                    error('EIFEMParametrization:noData', 'No files matching %s in %s.', ...
                        pattern, cParams.folder);
                end
            else
                error('EIFEMParametrization:noData', 'Give the training samples as s.data or s.folder.');
            end
        end

        function n = getNumberOfSamples(obj)
            if isempty(obj.files)
                n = numel(obj.samples);
            else
                n = numel(obj.files);
            end
        end

        function [E, label] = getSample(obj, k)
            if isempty(obj.files)
                E     = obj.samples(k);
                label = sprintf('Sample %d', k);
            else
                label = obj.files(k).name;
                d     = load(fullfile(obj.files(k).folder, label), 'EIFEoper');
                E     = d.EIFEoper;
            end
        end

        function data = collectTrainingData(obj)
            n = obj.getNumberOfSamples();
            for k = 1:n
                [E, label] = obj.getSample(k);
                if ~isfield(E,'params')
                    error('EIFEMParametrization:noParams', ...
                        '%s has no EIFEoper.params; regenerate it with the current training.', label);
                end
                if k == 1
                    data = obj.allocate(E, n);
                elseif numel(E.params) ~= size(data.params,2)
                    error('EIFEMParametrization:nParam', '%s has %d parameters, expected %d.', ...
                        label, numel(E.params), size(data.params,2));
                end
                data.params(k,:)  = E.params(:)';
                data.Kcoarse(:,k) = E.Kcoarse(:);
                data.T(:,k)       = E.T(:);
                data.Tdef(:,k)    = E.Tdef(:);
                data.Trb(:,k)     = E.Trb(:);
            end
        end

        function data = allocate(~, E, n)
            data.params     = zeros(n, numel(E.params));
            data.paramNames = {};
            if isfield(E,'paramNames'), data.paramNames = E.paramNames; end
            data.Kcoarse = zeros(numel(E.Kcoarse), n);
            data.T       = zeros(numel(E.T), n);
            data.Tdef    = zeros(numel(E.Tdef), n);
            data.Trb     = zeros(numel(E.Trb), n);
            data.shape.Kcoarse = size(E.Kcoarse);
            data.shape.T       = size(E.T);
        end

        function f = createField(obj, S, shape, params)
            s.snapshots = S;
            s.params    = params;
            s.shape     = shape;
            s.interpolator = obj.interpolator;
            f = ParametrizedField(s);
        end

    end

end
