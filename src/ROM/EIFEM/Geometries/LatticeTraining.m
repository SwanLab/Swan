classdef LatticeTraining < handle
    % Offline EIFEM training of the X-lattice cell (mesh_square_X_solid)
    % for a range of hole scales h. For each h it saves the EIFE operator
    % to <outputFolder>/data_<h>.mat.
    %
    %   LatticeTraining()            % defaults below
    %   LatticeTraining(s)           % s.h, s.outputFolder optional overrides

    properties (Access = private)
        h
        Nr
        Ntheta
        connec
        CoarseOrder
        Length
        young
        poisson
        nSubdomains
        domainIndices
        basisType
        dirac
        outputFolder
    end

    methods (Access = public)

        function obj = LatticeTraining(cParams)
            if nargin < 1, cParams = struct(); end
            obj.init(cParams)
            if ~isfolder(obj.outputFolder)
                mkdir(obj.outputFolder);
            end

            for i = 1:length(obj.h)
                m = obj.createReferenceMesh(obj.h(i));
                if i == 1
                    obj.connec = m.connec;
                end

                % All cells must share the same topology
                if ~isequal(size(m.connec),size(obj.connec)) || norm(m.connec-obj.connec)>0
                    break
                end

                EIFEoper = obj.train(m);
                EIFEoper.params     = obj.h(i);
                EIFEoper.paramNames = {'h'};
                filePath = fullfile(obj.outputFolder, ['data_' num2str(obj.h(i), '%.3f') '.mat']);
                save(filePath,'EIFEoper')
            end
        end

    end

    methods (Access = private)

        function init(obj,cParams)
            obj.h             = 0.8:0.01:0.96;
            obj.Nr            = 10;
            obj.Ntheta        = 10;
            obj.CoarseOrder   = 1;
            obj.Length        = 1;
            obj.young         = 1;
            obj.poisson       = 1/3;
            obj.nSubdomains   = [5 5];
            obj.domainIndices = [3 3];
            obj.basisType     = 'Continuous';
            obj.dirac         = true;
            obj.outputFolder  = fullfile('.','EPFL','dataLattice');
            if isfield(cParams,'h'),            obj.h            = cParams.h;            end
            if isfield(cParams,'outputFolder'), obj.outputFolder = cParams.outputFolder; end
        end

        function EIFEoper = train(obj,mesh)
            s.mesh          = mesh;
            s.nSubdomains   = obj.nSubdomains;
            s.domainIndices = obj.domainIndices;
            s.type          = obj.basisType;
            s.Coarseorder   = obj.CoarseOrder;
            e    = EIFEMTraining(s);
            data = e.train(obj.createMaterial(e.meshDomain));

            data.type        = obj.basisType;
            data.Coarseorder = obj.CoarseOrder;
            data.dirac       = obj.dirac;
            data.material    = obj.createMaterial(mesh);
            p = OfflineDataProcessor(data);
            EIFEoper = p.computeROMbasis();

            % Fields kept for compatibility with the old data files
            EIFEoper.U         = EIFEoper.T(:);   % = Udef + Urb
            EIFEoper.snapshots = data.uSbd;
        end

        function C = createMaterial(obj,mesh)
            N      = mesh.ndim;
            E      = ConstantFunction.create(obj.young,mesh);
            nu     = ConstantFunction.create(obj.poisson,mesh);
            lam    = LameParametersConverter;
            mu     = Expand(lam.computeShearFromYoungAndPoisson(E,nu),4);
            lambda = Expand(lam.computeLambdaFromYoungAndPoisson(E,nu,N),4);
            I      = ConstantFunction.create(eye4D(N),mesh);
            IxI    = ConstantFunction.create(kronEye(N),mesh);
            C      = 2*mu.*I + lambda.*IxI;
        end

        function mesh = createReferenceMesh(obj,h)
            m        = mesh_square_X_solid(obj.Length,h,obj.Nr,obj.Ntheta);
            s.coord  = m.coord;
            s.connec = m.connec;
            mesh     = Mesh.create(s);
        end

    end

end
