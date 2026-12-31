classdef LatticeTraining2param < handle
    % Offline EIFEM training of the framed X-lattice cell (meshLattice2param)
    % over a grid of frame thicknesses tFrame and bar widths h (both bars
    % share the same width, h1 = h2).
    %
    %   t    = LatticeTraining2param(s);   % s.h, s.tFrame optional overrides
    %                                      % s.meshGenerator optional, default
    %                                      % @meshLattice2param (e.g.
    %                                      % @meshLattice2paramConforming)
    %   data = t.compute();
    %
    % data is a struct array with one EIFE operator per training sample,
    % data(k).params = [tFrame, h]. It can be passed directly to
    % EIFEMParametrization (s.data = data).

    properties (Access = private)
        h1
        h2
        tFrame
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
        meshGenerator
    end

    methods (Access = public)

        function obj = LatticeTraining2param(cParams)
            if nargin < 1, cParams = struct(); end
            obj.init(cParams)
        end

        function data = compute(obj)
            nSamples = length(obj.tFrame)*length(obj.h1);
            data     = cell(1,nSamples);
            k = 1;
            for i = 1:length(obj.tFrame)
                for j = 1:length(obj.h1)
                    m = obj.createReferenceMesh(obj.h1(j),obj.h2(j),obj.tFrame(i));
                    obj.checkTopology(m);

                    EIFEoper = obj.train(m);
                    EIFEoper.params     = [obj.tFrame(i), obj.h1(j)];
                    EIFEoper.paramNames = {'tFrame','h'};
                    data{k} = EIFEoper;
                    k = k + 1;
                end
            end
            data = [data{:}];
        end

    end

    methods (Access = private)

        function init(obj,cParams)
            obj.h1            = 0.06:0.025:0.4;
            obj.tFrame        = 0.06:0.025:0.4;
            obj.Nr            = 4;
            obj.Ntheta        = 4;
            obj.CoarseOrder   = 1;
            obj.Length        = 2;
            obj.young         = 1;
            obj.poisson       = 1/3;
            obj.nSubdomains   = [5 5];
            obj.domainIndices = [3 3];
            obj.basisType     = 'Continuous';
            obj.dirac         = true;
            obj.meshGenerator = @meshLattice2param;
            if isfield(cParams,'h'),      obj.h1     = cParams.h;      end
            if isfield(cParams,'tFrame'), obj.tFrame = cParams.tFrame; end
            if isfield(cParams,'meshGenerator')
                obj.meshGenerator = cParams.meshGenerator;
            end
            obj.h2 = obj.h1;
        end

        function checkTopology(obj,m)
            % All cells must share the same topology
            if isempty(obj.connec)
                obj.connec = m.connec;
            elseif ~isequal(m.connec, obj.connec)
                error('LatticeTraining2param:topology', ...
                    'Lattice meshes for different parameters have different connectivity.');
            end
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

        function mesh = createReferenceMesh(obj,h1,h2,tFrame)
            mesh = obj.meshGenerator(obj.Length/2,tFrame,h1,h2,obj.Nr,obj.Ntheta);
        end

    end

end
