classdef CoarseOperatorGenerator < handle

    properties (Access = private)
        mesh
        ndim
        young
        poisson
        geometry
        geometryParams
        inclusionType
        bounds
        method
        nSubdomains
        domainIndices
        basisType
        coarseOrder
        dirac
        plotSolidMapping
    end

    methods (Access = public)

        function obj = CoarseOperatorGenerator(cParams)
            obj.init(cParams)
        end

        function data = compute(obj)
            training = obj.computeTrainingData();
            EIFEoper = obj.computeReducedOperators(training);

            data.T        = EIFEoper.T;
            data.Kcoarse  = full(EIFEoper.Kcoarse);
            data.mesh     = obj.mesh;
            data.settings = obj.getSettings(EIFEoper.T);
            if ~isempty(training.coarseCoord)
                data.coarseCoord = training.coarseCoord;   % coarse nodes, needed online
            end
        end

    end

    methods (Access = private)

        function init(obj,cParams)
            obj.mesh             = cParams.mesh;
            obj.ndim             = cParams.mesh.ndim;
            obj.young            = cParams.young;
            obj.poisson          = cParams.poisson;
            obj.method           = cParams.method;
            obj.basisType        = cParams.basisType;
            obj.coarseOrder      = cParams.coarseOrder;
            obj.dirac            = obj.getOptional(cParams,'dirac',true);
            obj.plotSolidMapping = obj.getOptional(cParams,'plotSolidMapping',true);
            obj.initSubdomains(cParams);
            obj.initInclusion(cParams);
        end

        function initSubdomains(obj,cParams)
            switch obj.method
                case 'Multiscale'
                    obj.nSubdomains   = ones(1,obj.ndim);
                    obj.domainIndices = ones(1,obj.ndim);
                case 'EIFEM'
                    obj.nSubdomains   = cParams.nSubdomains;
                    obj.domainIndices = cParams.domainIndices;
                otherwise
                    error('Unknown method. Use Multiscale or EIFEM.');
            end
        end

        function initInclusion(obj,cParams)
            obj.inclusionType = cParams.inclusionType;            % None / Void / Weak
            if ~strcmp(obj.inclusionType,'None')
                obj.geometryParams = cParams.geometry;            % saved in settings
                obj.geometry       = GeometricalFunction(cParams.geometry);
                obj.bounds         = cParams.bounds;
            end
        end

        %% 1. Harmonic extension

        function data = computeTrainingData(obj)
            s.mesh             = obj.mesh;
            s.nSubdomains      = obj.nSubdomains;
            s.domainIndices    = obj.domainIndices;
            s.type             = obj.basisType;
            s.Coarseorder      = obj.coarseOrder;
            s.inclusionType    = obj.inclusionType;
            s.plotSolidMapping = obj.plotSolidMapping;
            if strcmp(obj.inclusionType,'Weak') && any(strcmp(obj.basisType,{'Discontinuous','ContinuousWeak'}))
                s.solidMesh = ReferenceCellMesh.cut(obj.mesh, obj.geometryParams);   % only to detect solid segments
            end
            training  = EIFEMTraining(s);
            matDomain = obj.createMaterial(training.meshDomain);
            data      = training.train(matDomain);
        end

        %% 2. Reduced operators

        function EIFEoper = computeReducedOperators(obj,data)
            switch obj.method
                case 'Multiscale'
                    T                = data.uSbd;
                    K                = data.LHSsbd;
                    EIFEoper.T       = T;
                    EIFEoper.Kcoarse = T'*K*T;
                case 'EIFEM'
                    data.Coarseorder = obj.coarseOrder;
                    data.type        = obj.basisType;
                    data.material    = obj.createMaterial(obj.mesh);
                    data.dirac       = obj.dirac;
                    p                = OfflineDataProcessor(data);
                    EIFEoper         = p.computeROMbasis();
            end
        end


        %% Material and stiffness

        function material = createMaterial(obj,m)
            switch obj.inclusionType
                case 'Weak'
                    s.mesh    = m;
                    s.geomFun = obj.geometry;
                    s.bounds  = obj.bounds;
                    s.E       = obj.young;
                    s.nu      = obj.poisson;
                    mt        = MaterialTraining(s);
                    material  = mt.create();
                otherwise
                    material = obj.createIsotropicMaterial(m);
            end
        end

        function material = createIsotropicMaterial(obj,m)
            N   = obj.ndim;
            E   = ConstantFunction.create(obj.young,m);
            nu  = ConstantFunction.create(obj.poisson,m);
            lam = LameParametersConverter;

            mu     = lam.computeShearFromYoungAndPoisson(E,nu);     mu     = Expand(mu,4);
            lambda = lam.computeLambdaFromYoungAndPoisson(E,nu,N);  lambda = Expand(lambda,4);
            I      = ConstantFunction.create(eye4D(N),m);
            IxI    = ConstantFunction.create(kronEye(N),m);

            material = 2*mu.*I + lambda.*IxI;
        end


        %% Metadata

        function st = getSettings(obj,T)
            st.method        = obj.method;
            st.basisType     = obj.basisType;
            st.coarseOrder   = obj.coarseOrder;
            st.nCoarseModes  = size(T,2);
            st.dirac         = obj.dirac;
            st.nSubdomains   = obj.nSubdomains;
            st.domainIndices = obj.domainIndices;
            st.inclusionType = obj.inclusionType;
            st.geometry      = obj.geometryParams;
            st.bounds        = obj.bounds;
            st.young         = obj.young;
            st.poisson       = obj.poisson;
            st.ndim          = obj.ndim;
            st.nNodes        = obj.mesh.nnodes;
            st.nElements     = obj.mesh.nelem;
        end

    end

    methods (Access = private, Static)

        function v = getOptional(s,name,default)
            if isfield(s,name) && ~isempty(s.(name))
                v = s.(name);
            else
                v = default;
            end
        end

    end

end
