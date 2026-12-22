classdef TrainedRVE < handle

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

    properties (Access = private)


    end

    properties (Access = private)

    end

    methods (Access = public)

        function obj = TrainedRVE(filename)
            obj.init(filename)

        end

    end

    methods (Access = private)

        function init(obj,data)
            % data: EIFEoper struct (training or EIFEMParametrization
            % result) or the name of a .mat file that holds one.
            if ischar(data) || isstring(data)
                d    = load(data,'EIFEoper');
                data = d.EIFEoper;
            end
            obj.Kcoarse = data.Kcoarse;
            obj.Tdef    = data.Tdef;
            obj.Trb     = data.Trb;
            optional = {'T','dKcoarse','dUdef','dUrb','dU'};
            for i = 1:numel(optional)
                if isfield(data,optional{i})
                    obj.(optional{i}) = data.(optional{i});
                end
            end

            obj.ndimf   = 2;
            %             obj.PhiDef  = EIFEoper.RECONSTRUCTION.DEF_DISP.BASIS;
            %             obj.PhiRb   = EIFEoper.RECONSTRUCTION.RB_DISP.BASIS;
            %             obj.Grb     = EIFEoper.Grb;
        end

    end

end