classdef ElasticHarmonicExtension < handle
    % Elastic extension of Dirichlet data prescribed weakly, through Lagrange
    % multipliers, on a list of boundary patches (cell of BoundaryMesh).
    %   Continuous coarse functions   : one patch, the outer boundary.
    %   Discontinuous coarse functions: one patch per boundary face.
    % The coarse functions are ordered patch by patch (see CoarseFunctions).
    %
    % uFun can be Lagrangian, modal or rigid body. solve returns its dofs: nodal
    % values if Lagrangian, one coefficient per mode otherwise.
    % lambdaFun can be:
    %   a cell, one function per patch   : independent multipliers per patch.
    %   one modal or rigid body function : the same modes shared by all patches.
    % Optional patchId (one entry per coarse function) gives the patch of
    % each function when the patches do not all carry the same number of
    % functions (e.g. solid segments of weak inclusions). By default the
    % functions are split evenly among the patches.

    properties (Access = private)
        mesh
        uFun
        lambdaFun      % cell, one multiplier field per patch
        material
        dirichletFun
        bMesh          % cell of BoundaryMesh (.mesh, .globalConnec)
        nLambda
        lambDofsGlobal
        patchId
    end

    methods (Access = public)

        function obj = ElasticHarmonicExtension(cParams)
            obj.init(cParams);
        end

        function [u, lambda, K] = solve(obj)
            RHS = obj.computeRHS();
            [LHS,K] = obj.computeLHS();
            [u, lambda] = obj.computeSolution(LHS,RHS);
        end

    end

    methods (Access = private)

        function init(obj, cParams)
            obj.mesh         = cParams.mesh;
            obj.uFun         = cParams.uFun;
            obj.material     = cParams.material;
            obj.dirichletFun = cParams.dirichletFun;
            obj.bMesh        = cParams.bMesh;
            if ~iscell(obj.bMesh)
                obj.bMesh = {obj.bMesh};
            end
            if iscell(cParams.lambdaFun)
                obj.setIndependentMultipliers(cParams.lambdaFun);
            else
                obj.setSharedMultiplier(cParams.lambdaFun);
            end
            obj.initPatchId(cParams);
        end

        function initPatchId(obj, cParams)
            nD = numel(obj.dirichletFun);
            if isfield(cParams, 'patchId') && ~isempty(cParams.patchId)
                obj.patchId = cParams.patchId;
            else
                nPatch      = numel(obj.lambdaFun);
                obj.patchId = repelem(1:nPatch, nD/nPatch);
            end
            assert(numel(obj.patchId) == nD, 'One patchId per coarse function is required.');
        end

        function setIndependentMultipliers(obj, lambda)
            obj.lambdaFun = lambda;
            offset = 0;
            for i = 1:numel(lambda)
                nLi = lambda{i}.nDofs;
                obj.lambDofsGlobal{i} = offset + (1:nLi);
                offset = offset + nLi;
            end
            obj.nLambda = offset;
        end

        function setSharedMultiplier(obj, lambda)
            for i = 1:numel(obj.bMesh)
                [obj.lambdaFun{i}, obj.lambDofsGlobal{i}] = lambda.restrictToBoundary(obj.bMesh{i});
            end
            obj.nLambda = lambda.nDofs;
        end

        function K = computeKfine(obj)
            C = obj.material;
            f = @(u, v) DDP(SymGrad(v), DDP(C, SymGrad(u)));
            K = IntegrateLHS(f, obj.uFun, obj.uFun, obj.mesh, 'Domain', 2);
        end

        function [LHS,K] = computeLHS(obj)
            K   = obj.computeKfine();
            C   = obj.computeCouplingMatrix();
            Z   = sparse(obj.nLambda, obj.nLambda);
            LHS = [K C; C' Z];
        end

        function C = computeCouplingMatrix(obj)
            f = @(u, v) DP(v, u);
            C = sparse(obj.uFun.nDofs, obj.nLambda);
            for i = 1:numel(obj.bMesh)
                [uB, iGlob] = obj.uFun.restrictToBoundary(obj.bMesh{i});
                jGlob  = obj.lambDofsGlobal{i};
                lhsLoc = IntegrateLHS(f, uB, obj.lambdaFun{i}, obj.bMesh{i}.mesh, 'Domain', 2);
                [iLoc, jLoc, vals] = find(lhsLoc);
                Ci = sparse(iGlob(iLoc), jGlob(jLoc), vals, obj.uFun.nDofs, obj.nLambda);
                C  = C + Ci;
            end
        end

        function RHS = computeRHS(obj)
            uD     = obj.dirichletFun;
            nPatch = numel(obj.lambdaFun);
            rDir = zeros(obj.nLambda, numel(uD));
            for iPatch = 1:nPatch
                lambdaDofs = obj.lambDofsGlobal{iPatch};
                coarseIds  = find(obj.patchId == iPatch);
                for iD = coarseIds
                    f  = @(v) DP(v, uD{iD});
                    ri = IntegrateRHS(f, obj.lambdaFun{iPatch}, obj.bMesh{iPatch}.mesh, 'Domain', 2);
                    rDir(lambdaDofs, iD) = ri;
                end
            end
            Z   = sparse(obj.uFun.nDofs, numel(uD));
            RHS = [Z; rDir];
        end

        function [u, lambda] = computeSolution(obj, LHS,RHS)
            sol = LHS \ RHS;
            u      = sol(1:obj.uFun.nDofs, :);
            lambda = -sol(obj.uFun.nDofs+1:end, :);
        end

    end

end
