classdef EIFEMTraining < handle

    properties (GetAccess = public, SetAccess = private)
        refMesh
        Coarseorder
        meshDomain
    end

    properties (Access = private)
        DDdofManager
        domainIndices
        tolSameNode
        cellMeshes
        nSubdomains
        geometryType
        levelSet
        type
        inclusionType
        solidSegments
        solidMesh
        plotSolidMapping
    end

    methods (Access = public)

        function obj = EIFEMTraining(cParams)
            obj.init(cParams);
            obj.createTrainingMesh();
        end

        function data = train(obj,material)
            bMesh     = obj.createBoundaryMesh();
            uFun      = obj.createDisplacementFun();
            lambdaFun = obj.createLagrangeMultiplier(bMesh);
            [coarseFun,patchId,data.coarseCoord] = obj.createCoarseFunctions(bMesh);

            [u, ~, K] = obj.solveHarmonicExtension(obj.meshDomain,bMesh,material,uFun,lambdaFun,coarseFun,patchId);
            
            [data.uSbd, data.LHSsbd] = obj.extractDomainData(u, K);
            data.mesh = obj.refMesh;
        end

    end

    methods (Access = private)

        function init(obj, cParams)
            obj.refMesh       = cParams.mesh;
            obj.nSubdomains   = cParams.nSubdomains;
            obj.domainIndices = cParams.domainIndices;
            obj.tolSameNode   = 1e-11;
            obj.Coarseorder   = cParams.Coarseorder;
            obj.type          = cParams.type;
            obj.inclusionType = obj.getOptional(cParams,'inclusionType','None');
            isWeak            = strcmp(obj.inclusionType,'Weak');
            obj.solidSegments = strcmp(obj.type,'Discontinuous') && obj.refMesh.ndim == 2 ...
                                && (isWeak || all(obj.nSubdomains == 1));
            if strcmp(obj.type,'ContinuousWeak')
                obj.solidMesh        = obj.getOptional(cParams,'solidMesh',obj.refMesh);  % Void / None: all the mesh is solid
                obj.plotSolidMapping = false;
            end
            if obj.solidSegments
                obj.solidMesh        = obj.getOptional(cParams,'solidMesh',obj.refMesh);  % Void / None: all the mesh is solid
                obj.plotSolidMapping = isWeak && cParams.plotSolidMapping;
                if any(obj.nSubdomains > 1)
                    error('EIFEMTraining: solid segments are only available for the isolated cell.');
                end
            end
        end

        function bMesh = createBoundaryMesh(obj)
            switch obj.type
                case {'Continuous','ContinuousWeak'}
                    bMesh = obj.meshDomain.createBoxBoundaryMesh();
                case 'Discontinuous'
                    if obj.meshDomain.ndim == 2
                        bMesh = obj.createSideMeshes(obj.meshDomain);  % does not bridge holes on the sides
                    else
                        bMesh = obj.meshDomain.createBoundaryMesh();            % 3D: exterior faces
                    end
            end
        end

        function lambdaFun = createLagrangeMultiplier(obj,bMesh)
            lambdaFun = cell(1, numel(bMesh));
            for i = 1:numel(bMesh)
                lambdaFun{i} = LagrangianFunction.create(bMesh{i}.mesh, obj.meshDomain.ndim, 'P1');
            end
        end

        function uFun = createDisplacementFun(obj)
             uFun      = LagrangianFunction.create(obj.meshDomain, obj.meshDomain.ndim, 'P1');
        end

        function createTrainingMesh(obj)
            if sum(obj.nSubdomains > 1) >= 1
                bS = obj.refMesh.createBoundaryMesh();
                [mD, mSb, iC, lG, iCR, ~] = obj.createMeshDomain(obj.refMesh);
                obj.cellMeshes   = mSb;
                obj.meshDomain   = mD;
                obj.DDdofManager = obj.createDomainDecompositionDofManager(iC, lG, bS, obj.refMesh, iCR);
            else
                obj.cellMeshes = {obj.refMesh};
                obj.meshDomain = obj.refMesh;
            end
        end

        function [mD, mSb, iC, lG, iCR, discMesh] = createMeshDomain(obj, mR)
            s.nsubdomains   = obj.nSubdomains;
            s.meshReference = mR;
            s.tolSameNode   = obj.tolSameNode;
            s.geometryType  = obj.geometryType;
            m               = MeshCreatorFromRVE.create(s);
            [mD, mSb, iC, ~, lG, iCR, discMesh] = m.create();
        end

        function [u, lhs] = extractDomainData(obj, uC, LHS)
            if sum(obj.nSubdomains > 1) >= 1
                u   = obj.extractDomainDisplacements(uC);
                lhs = 1;
            else
                u   = full(uC);
                lhs = LHS;
            end
        end

        function u = extractDomainDisplacements(obj, uC)
            ntest = size(uC, 2);
            ind   = obj.getFlatSubdomainIndex();
            u     = zeros(obj.refMesh.nnodes*obj.refMesh.ndim, ntest); 
            
            for i = 1:ntest
                uD = obj.DDdofManager.global2local(uC(:, i));
                u(:, i) = uD(:, ind);
            end
        end

        function lhs = extractDomainLHS(obj, LHS)
            lhs = obj.DDdofManager.global2localMatrix(LHS);
            ind = obj.getFlatSubdomainIndex();
            lhs = lhs(:, :, ind);
        end

        function ind = getFlatSubdomainIndex(obj)
            % Encapsulates 2D/3D subdomain index mapping
            if obj.refMesh.ndim == 2
                ind = (obj.domainIndices(1) - 1) * obj.nSubdomains(1) + obj.domainIndices(2);
            else
                ind = obj.nSubdomains(1) * obj.nSubdomains(2) * (obj.domainIndices(3) - 1) ...
                    + obj.nSubdomains(1) * (obj.domainIndices(2) - 1) + obj.domainIndices(1);
            end
        end

        function d = createDomainDecompositionDofManager(obj, iC, lG, bS, mR, iCR)
            s.nSubdomains            = obj.nSubdomains;
            s.interfaceConnec        = iC;
            s.interfaceConnecReshaped = iCR;
            s.locGlobConnec          = lG;
            s.nBoundaryNodes         = bS{1}.mesh.nnodes;
            s.nReferenceNodes        = mR.nnodes;
            s.nNodes                 = obj.meshDomain.nnodes;
            s.nDimf                  = obj.meshDomain.ndim;

            % Dynamic instantiation based on dimension
            dimSuffix    = ternary(obj.refMesh.ndim == 3, '3D', '');
            managerClass = ['DomainDecompositionDofManager' dimSuffix];
            d            = feval(managerClass, s);
        end

        function [dF, patchId, coarseCoord] = createCoarseFunctions(obj, bMesh)
            s.mesh  = bMesh;
            s.order = obj.Coarseorder;
            s.type  = obj.type;
            if obj.solidSegments   % 2D discontinuous: functions on each solid segment
                s.solidNodes = obj.computeSolidNodes(bMesh);
            end
            if strcmp(obj.type,'ContinuousWeak')
                xCell         = obj.computeCoarseCoord();          % coarse nodes of the reference cell
                s.coarseCoord = obj.replicateCoarseCoord(xCell);   % repeated along the training domain
            end
            cf            = CoarseFunctionsFactory.create(s);
            [dF, patchId] = cf.getAnalytical();
            coarseCoord   = [];
            if obj.solidSegments
                coarseCoord = obj.computeSegmentCoord(bMesh, s.solidNodes);
            end
            if strcmp(obj.type,'ContinuousWeak')
                s.mesh        = obj.refMesh.createBoxBoundaryMesh();
                s.coarseCoord = xCell;
                cfCell        = CoarseFunctionsFactory.create(s);
                coarseCoord   = cfCell.getCoarseCoord();           % sorted nodes of the cell
            end
        end

        function xC = computeSegmentCoord(obj, bMesh, solidNodes)
            % Discontinuous: order+1 nodes on each solid segment, ordered as
            % the coarse functions (side by side, segment by segment)
            t  = (0:obj.Coarseorder)'/obj.Coarseorder;
            xC = zeros(0,2);
            for k = 1:numel(bMesh)
                xEnds = sortrows(bMesh{k}.mesh.coord(solidNodes{k},:), 3 - ceil(k/2));
                for i = 1:2:size(xEnds,1)
                    xC = [xC; xEnds(i,:) + t.*(xEnds(i+1,:) - xEnds(i,:))]; %#ok<AGROW>
                end
            end
        end

        function xC = computeCoarseCoord(obj)
            x          = obj.refMesh.coord;
            lo         = min(x);  hi = max(x);
            corners    = [lo; hi(1) lo(2); hi; lo(1) hi(2)];
            dist       = min(pdist2(corners, x), [], 2);
            corners    = corners(dist < 1e-6*max(hi - lo), :);
            bSide      = obj.createSideMeshes(obj.refMesh);
            solidNodes = obj.computeSolidNodes(bSide);
            xC         = corners;
            for k = 1:numel(bSide)
                xSide = bSide{k}.mesh.coord;
                xEnds = xSide(solidNodes{k},:);
                [~,iC] = min(pdist2(xSide, corners), [], 1);
                isNext = ismember(xEnds, xSide(iC,:), 'rows');
                xC     = [xC; xEnds(~isNext,:)]; 
            end
        end

        function xD = replicateCoarseCoord(obj, xCell)
            % Copies of the cell coarse nodes on the boundary of the training domain
            L   = max(obj.refMesh.coord) - min(obj.refMesh.coord);
            lo  = min(obj.meshDomain.coord);
            hi  = max(obj.meshDomain.coord);
            n   = round((hi - lo)./L);
            tol = 1e-8*max(hi - lo);
            xD  = zeros(0,2);
            for i = 1:n(1)
                for j = 1:n(2)
                    xD = [xD; xCell + [i-1, j-1].*L]; %#ok<AGROW>
                end
            end
            onBox = any(abs(xD - lo) < tol | abs(xD - hi) < tol, 2);
            xD    = uniquetol(xD(onBox,:), 1e-8, 'ByRows', true);
        end

        function solidNodes = computeSolidNodes(obj, bMesh)
            bSolid     = obj.createSideMeshes(obj.solidMesh);
            solidNodes = cell(1, numel(bSolid));
            for k = 1:numel(bSolid)
                xEnds  = obj.computeSegmentEnds(bSolid{k}.mesh);
                xSide  = bMesh{k}.mesh.coord;
                mapped = zeros(size(xEnds,1), 1);
                for j = 1:size(xEnds,1)
                    [~, mapped(j)] = min(vecnorm(xSide - xEnds(j,:), 2, 2));
                end
                solidNodes{k} = mapped;
            end
            if obj.plotSolidMapping
                obj.plotSolidNodes(bMesh, bSolid, solidNodes);
            end
        end

        function plotSolidNodes(obj, bMesh, bSolid, solidNodes)
            figure;
            for k = 1:numel(bSolid)
                subplot(2,2,k); hold on; axis equal; grid on;
                xB   = bMesh{k}.mesh.coord;
                xS   = bSolid{k}.mesh.coord;
                xE   = obj.computeSegmentEnds(bSolid{k}.mesh);
                xMap = xB(solidNodes{k},:);
                plot(xB(:,1), xB(:,2), 'b.', 'MarkerSize',10);
                plot(xS(:,1), xS(:,2), 'g.', 'MarkerSize',12);
                plot(xMap(:,1), xMap(:,2), 'ro', 'MarkerSize',9, 'LineWidth',1.5);
                for j = 1:size(xE,1)
                    plot([xE(j,1), xMap(j,1)], [xE(j,2), xMap(j,2)], 'k--');
                end
                title(sprintf('Interface %d',k)); xlabel('X'); ylabel('Y');
                if k == 1
                    legend('Complete boundary','Solid boundary','Mapped nodes','Mapping distance');
                end
                hold off;
            end
        end

        function bMesh = createSideMeshes(obj, mesh)
            % 2D: one BoundaryMesh per side of the box (same order as
            % createBoundaryMesh), built only from the exterior element edges
            % lying on it, so holes cutting a side are not bridged
            x     = mesh.coord;
            tol   = 1e-10*max(max(x) - min(x));
            edges = obj.computeExteriorEdges(mesh.connec);
            bMesh = cell(4,1);
            for d = 1:2
                for side = 1:2
                    if side == 1, xL = min(x(:,d)); else, xL = max(x(:,d)); end
                    onLine     = abs(x(:,d) - xL) <= tol;
                    sideEdges  = edges(all(reshape(onLine(edges),size(edges)),2),:);
                    ids        = unique(sideEdges(:));
                    [~,connec] = ismember(sideEdges, ids);
                    t          = x(ids, 3-d);                 % coordinate along the side
                    swap       = t(connec(:,1)) > t(connec(:,2));
                    connec(swap,:) = connec(swap,[2 1]);
                    [~,order]  = sort(t(connec(:,1)));
                    nodes      = false(mesh.nnodes,1);
                    nodes(ids) = true;
                    s.connec           = connec(order,:);
                    s.coord            = x(ids,:);
                    s.nodesInBoxFaces  = nodes;
                    s.dimension        = d;
                    s.kFace            = mesh.kFace;
                    s.isRectangularBox = true;
                    bMesh{(d-1)*2 + side} = BoundaryMesh(s);
                end
            end
        end

        function [u, lambda, K] = solveHarmonicExtension(~,mesh,bMesh,material,uFun,lambdaFun,coarseFun,patchId)
            s.mesh         = mesh;
            s.bMesh        = bMesh;
            s.lambdaFun    = lambdaFun;
            s.uFun         = uFun;
            s.material     = material;
            s.dirichletFun = coarseFun;
            s.patchId      = patchId;

            elasExt            = ElasticHarmonicExtension(s);
            [u, lambda, K] = elasExt.solve();
        end

    end

    methods (Access = private, Static)

        function edges = computeExteriorEdges(connec)
            % Edges that belong to a single element (linear tri/quad)
            n        = size(connec,2);
            e        = [connec(:), reshape(connec(:,[2:n 1]),[],1)];
            [e,~,ic] = unique(sort(e,2), 'rows');
            edges    = e(accumarray(ic,1) == 1,:);
        end

        function xEnds = computeSegmentEnds(m)
            % Nodes that belong to a single boundary edge: segment ends
            [nodes,~,idx] = unique(m.connec(:));
            counts        = accumarray(idx, 1);
            xEnds         = m.coord(nodes(counts == 1),:);
        end

        function v = getOptional(s, name, default)
            if isfield(s, name) && ~isempty(s.(name))
                v = s.(name);
            else
                v = default;
            end
        end

    end

end

function val = ternary(cond, trueVal, falseVal)
    if cond, val = trueVal; else, val = falseVal; end
end