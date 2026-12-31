classdef OfflineDataProcessor < handle

    properties (Access = private)
        mesh
        LHS
        Coarseorder
        fValuesTraining
        type
        material
        coarseCoord   % coarse nodes of the cell, only for ContinuousWeak
    end

    methods (Access = public)

        function obj = OfflineDataProcessor(cParams)
            obj.init(cParams)
        end

        function EIFEoper = computeROMbasis(obj)
            obj.LHS              = obj.computeLHS();
            bMesh                = obj.createBoundaryMesh();
            if strcmp(obj.type,'ContinuousWeak')
                obj.equilibrateSnapshots(bMesh);
            end

            [uDef,uRB,PhiD,PhiR] = obj.createReducedDispBasis();
            [LMdef,LMrb]         = obj.createLagrangeMultBasis(PhiD,uRB,bMesh);
            [Vfun,patchId]       = obj.createInterfaceModesFun(bMesh);

            [uD,uR]              = obj.solveHarmonicExtension(uDef,uRB,LMdef,LMrb,Vfun,patchId,bMesh);
            [T,Td,Tr]            = obj.computeInterscaleOperator(PhiD,PhiR,uD,uR);

            Kcoarse = T'*obj.LHS*T;

            EIFEoper.Kcoarse = Kcoarse;
            EIFEoper.T       = T;
            EIFEoper.Trb     = Tr;
            EIFEoper.Tdef    = Td;
            EIFEoper.PhiD    = PhiD;
            EIFEoper.PhiR    = PhiR;
            EIFEoper.Kfine   = obj.LHS;
            EIFEoper.mesh    = obj.mesh;
        end

    end

    methods (Access = private)

        function init(obj,cParams)
            obj.mesh            = cParams.mesh;
            obj.fValuesTraining = cParams.uSbd;
            obj.LHS             = cParams.LHSsbd;
            obj.Coarseorder     = cParams.Coarseorder;
            obj.type            = cParams.type;
            obj.material        = cParams.material;
            if isfield(cParams,'coarseCoord')
                obj.coarseCoord = cParams.coarseCoord;
            end
        end

        function bMesh = createBoundaryMesh(obj)
            switch obj.type
                case {'Continuous','ContinuousWeak'}
                    bMesh = obj.mesh.createBoxBoundaryMesh();
                case 'Discontinuous'
                    bMesh = obj.mesh.createBoundaryMesh();
            end
        end

        function equilibrateSnapshots(obj,bMesh)
            % Interior of the snapshots in equilibrium with the stiffness of the
            % isolated cell (the training one sees the neighbouring cells)
            nodes      = unique(bMesh{1}.globalConnec(:))';
            ndim       = obj.mesh.ndim;
            bDofs      = reshape(ndim*(nodes-1) + (1:ndim)',[],1);
            iDofs      = setdiff((1:size(obj.LHS,1))',bDofs);
            u          = obj.fValuesTraining;
            u(iDofs,:) = -obj.LHS(iDofs,iDofs)\(obj.LHS(iDofs,bDofs)*u(bDofs,:));
            obj.fValuesTraining = u;
        end

        function [uDef,uRB,PhiD,PhiR] = createReducedDispBasis(obj)
            uFun         = obj.createDispFun();
            uRB          = obj.projectToRigidBodyFun(uFun);
            uDEFSpaceFun = obj.projectToDeformationalSpace(uFun,uRB);
            PhiD         = obj.computeDeformationalModes(uDEFSpaceFun);
            uDef         = obj.createDeformationalFunction(PhiD);
            PhiR         = obj.getRigidBodyModes(uRB(1));
        end

        function [LMdef,LMrb] = createLagrangeMultBasis(obj,PhiD,uRB,bMesh)
            PsiD   = obj.computeSelfEquilibratedLagrange(PhiD);
            PsiDP1 = obj.projectDiracToP1(PsiD,bMesh);
            LMdef  = obj.createDeformationalFunction(PsiDP1);
            LMrb   = uRB(1); %only the first because we just want the basis!
        end

        function [Vfun,patchId] = createInterfaceModesFun(obj,bMesh)
            s.mesh  = bMesh;
            s.type  = obj.type;
            s.order = obj.Coarseorder;
            if strcmp(obj.type,'ContinuousWeak')
                s.coarseCoord = obj.coarseCoord;
            end
            cf             = CoarseFunctionsFactory.create(s);
            [Vfun,patchId] = cf.getAnalytical();
        end

        function [uD,uR] = solveHarmonicExtension(obj,uDef,uRB,LMdef,LMrb,Vfun,patchId,bMesh)
            % Amplitudes of the deformational and rigid body modes for each
            % interface mode
            s.mesh         = obj.mesh;
            s.material     = obj.material;
            s.bMesh        = bMesh;
            s.uFun         = ModalFunction.createFromFunctions({uRB(1),uDef});
            s.lambdaFun    = ModalFunction.createFromFunctions({LMrb,LMdef});
            s.dirichletFun = Vfun;
            s.patchId      = patchId;
            e  = ElasticHarmonicExtension(s);
            u  = full(e.solve());
            nR = uRB(1).nbasis;
            uR = u(1:nR,:);
            uD = u(nR+1:end,:);
        end

        function [T,Td,Tr] = computeInterscaleOperator(~,PhiD,PhiR,uD,uR)
            Td = PhiD*uD;
            Tr = PhiR*uR;
            T  = Tr+Td;
        end

        function uFun = createDispFun(obj)
            ntest  = size(obj.fValuesTraining,2);
            s.mesh  = obj.mesh;
            s.ndimf = obj.mesh.ndim;
            s.order = 'P1';
            for i = 1:ntest
                fValues   = obj.fValuesTraining(:,i);
                s.fValues = reshape(fValues,obj.mesh.ndim,[])' ;
                uFun(i)   = LagrangianFunction(s);
            end
        end

        function RBfun = projectToRigidBodyFun(obj,uFun)
            refPoint = (max(obj.mesh.coord)+min(obj.mesh.coord))/2;
            ntest    = size(uFun,2);
            for i = 1:ntest
                RBfun(i) = uFun(i).project('RigidBody',refPoint);
                % RBfun(i) = project(uFun(i),);
            end
        end

        function DEFfun = projectToDeformationalSpace(~,uFun,RBfun)
            ntest = size(uFun,2);
            for i = 1:ntest
                Df = uFun(i)-RBfun(i);
                DEFfun(i) = project(Df,'P1');
            end
        end

        function phiD = computeDeformationalModes(obj,DEFfun)
            val = obj.constructSnapshotMatrix(DEFfun);
            [U,S,~] = svd(val,"econ");
            tol = 1e-6;
            r = sum(diag(S) > tol);  % Count significant singular values
            phiD = U(:, 1:r);% Keep only the first r singular values
        end

        function fV = constructSnapshotMatrix(~,fun)
            ntest    = size(fun,2);
            fV =[];
            for i = 1:ntest
                val = fun(i).fValues;
                val = reshape(val',[],1);
                fV  = [fV val];
            end
        end

        function DefFun = createDeformationalFunction(obj,phiCoeff)
            phiCoeff = num2cell(phiCoeff,1);
            phiCoeff = cellfun(@(x) reshape(x', obj.mesh.ndim ,[])', phiCoeff, 'UniformOutput', false);
            functionType = {'P1'};
            functionType = repelem(functionType,size(phiCoeff,2));

            DefFun = ModalFunction.create(obj.mesh,phiCoeff,functionType);
        end

        function PhiR = getRigidBodyModes(~,RBfun)
            nbasis = RBfun.nbasis;
            for i = 1:nbasis
                fun = project(RBfun.basisFunctions{i},'P1');
                fValues = fun.fValues;
                fValues = reshape(fValues',[],1);
                PhiR(:,i) = fValues;
            end
        end

        function Psid = computeSelfEquilibratedLagrange(obj,phid) % Nodal forces
            Psid = obj.LHS*phid;
        end

        function tau = projectDiracToP1(obj,F,bMesh)
            % P1 tractions that do the same work as the nodal forces F, so
            % that integrating them gives the nodal products of the EIFEM
            u    = LagrangianFunction.create(obj.mesh,obj.mesh.ndim,'P1');
            M    = sparse(u.nDofs,u.nDofs);
            isBd = false(u.nDofs,1);
            for i = 1:numel(bMesh)
                [uB,dofs]    = u.restrictToBoundary(bMesh{i});
                Mi           = IntegrateLHS(@(u,v) DP(v,u),uB,uB,bMesh{i}.mesh,'Domain',2);
                M(dofs,dofs) = M(dofs,dofs) + Mi;
                isBd(dofs)   = true;
            end
            tau         = zeros(size(F));
            tau(isBd,:) = M(isBd,isBd)\F(isBd,:);
        end

        function K  = computeLHS(obj)
            C = obj.material;
            u = LagrangianFunction.create(obj.mesh,obj.mesh.ndim,'P1');
            K = IntegrateLHS(@(u,v) DDP(SymGrad(v),DDP(C,SymGrad(u))),u,u,obj.mesh,'Domain',2);
        end

    end

end
