classdef TrainedRVE < handle
    % Coarse operators of a reference cell used online by EIFEM:
    %   T       : downscaling operator (fine nodal displacements per coarse dof)
    %   Kcoarse : coarse stiffness matrix
    %
    % Input (one of):
    %   - struct with T and Kcoarse (CoarseOperatorGenerator results,
    %     OfflineDataProcessor EIFEoper)
    %   - .mat sample exported by TrainingDataset (T, Kcoarse, mesh, settings)
    %   - .mat with an EIFEoper struct (old format, may only have Tdef + Trb)

    properties (GetAccess = public , SetAccess = private)
        ndimf
        Kcoarse
        Tdef
        Trb
        T
        PhiDef
        PhiRb
        Grb
        dKcoarse
        dUrb
        dUdef
        dU
    end

    methods (Access = public)

        function obj = TrainedRVE(data)
            obj.init(data)
        end

    end

    methods (Access = private)

        function init(obj,data)
            op          = obj.readOperators(data);
            obj.Kcoarse = op.Kcoarse;                 % matrix, or @(mu) for parametric data
            if isnumeric(obj.Kcoarse)
                obj.Kcoarse = full(obj.Kcoarse);
            end
            obj.T       = obj.computeDownscaling(op);
            obj.readOptionalOperators(op);
            obj.ndimf   = 2;
        end

        function op = readOperators(~,data)
            if ischar(data) || isstring(data)
                op = load(data);
                if isfield(op,'EIFEoper')
                    op = op.EIFEoper;
                end
            else
                op = data;
            end
        end

        function T = computeDownscaling(~,op)
            if isfield(op,'T')
                T = op.T;
            else
                T = op.Tdef + op.Trb;
            end
        end

        function readOptionalOperators(obj,op)
            names = {'Tdef','Trb','dKcoarse','dUdef','dUrb','dU'};
            for i = 1:numel(names)
                if isfield(op,names{i})
                    obj.(names{i}) = op.(names{i});
                end
            end
        end

    end

end
