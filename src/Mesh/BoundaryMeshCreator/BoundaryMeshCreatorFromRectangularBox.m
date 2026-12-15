classdef BoundaryMeshCreatorFromRectangularBox < BoundaryMeshCreator

    properties (Access = private)
        nSides
        nFaces
        nDim
    end

    properties (Access = private)
        backgroundMesh
        dimension
    end

    methods (Access = public)

        function obj = BoundaryMeshCreatorFromRectangularBox(cParams)
            obj.init(cParams)
        end

        function b = create(obj)
            bMeshes = cell(obj.nFaces,1);
            for iDime = 1:obj.nDim
                for iSide = 1:obj.nSides
                    iFace = obj.computeIface(iSide,iDime);
                    bMeshes{iFace} = obj.createBoundaryMesh(iDime,iSide);
                end
            end
            b = bMeshes;
        end

    end

    methods (Access = private)

        function init(obj,cParams)
            obj.backgroundMesh = cParams.backgroundMesh;
            obj.dimension     = cParams.dimension;
            obj.nSides = 2;
            obj.nDim   = obj.backgroundMesh.ndim + obj.backgroundMesh.kFace;
            obj.nFaces = obj.nDim*obj.nSides;
        end

        function m = createBoundaryMesh(obj,iDime,iSide)
            nodes       = obj.obtainBoxNodes(iDime,iSide);
            coords      = obj.computeCoords(nodes);
            connec      = obj.computeConnectivities(nodes,iDime);
            s.connec      = connec;
            s.coord       = coords;
            s.nodesInBoxFaces = nodes;
            s.dimension  = iDime;
            s.kFace      = obj.backgroundMesh.kFace;
            s.isRectangularBox = true;
            m = BoundaryMesh(s);
        end

        function coords = computeCoords(obj,nodes)
            coords = obj.backgroundMesh.coord(nodes,:);
        end

        function connec = computeConnectivities(obj,nodes,iDime)
            facetCoords = obj.computeFacetCoords(nodes,iDime);
            switch obj.nDim
                case 2
                    connec = obj.computeConnectivities1D(facetCoords);
                case 3
                    connec = obj.computeConnectivities2D(nodes);
                    % connec = obj.extractBoundaryFromNodes(nodes);
            end
        end

        function nodes = obtainBoxNodes(obj,iDime,iSide)
            dim = obj.dimension(iDime);
            coordDim = obj.backgroundMesh.coord(:,dim);
            switch iSide
                case 1
                    xL = min(coordDim);
                case 2
                    xL = max(coordDim);
            end
            % nodes = coordDim == xL;
            nodes = abs(coordDim - xL) <= 1e-10;
        end

        function facetCoord = computeFacetCoords(obj,nodes,idime)
            coord      = obj.backgroundMesh.coord(nodes,:);
            facetDim   = setdiff(1:obj.nDim,idime);
            facetCoord = coord(:,obj.dimension(facetDim));
        end

        function iFace = computeIface(obj,iSide,iDime)
            iFace = (iDime-1)*obj.nSides + iSide;
        end

         function connecBoundary = computeConnectivities2D(obj, nodes)
            % Exterior facets of the volume mesh (faces belonging to a single
            % element), for any element type, keeping those whose nodes all
            % lie on this box face. Returned in the local numbering of the
            % face nodes (rows of s.coord).
            boundaryNodeIDs = find(nodes);
            exteriorFaces   = obj.computeExteriorFaces();
            isPatchFace     = all(ismember(exteriorFaces, boundaryNodeIDs), 2);
            [~, connecBoundary] = ismember(exteriorFaces(isPatchFace, :), boundaryNodeIDs);
        end

        function exteriorFaces = computeExteriorFaces(obj)
            m = obj.backgroundMesh;
            if isempty(m.faces)
                m.computeFaces();
            end
            faceCounts    = accumarray(m.faces.facesInElem(:), 1);
            exteriorFaces = m.faces.nodesInFaces(faceCounts == 1, :);
        end


    end

    methods (Access = private, Static)

        function connec = computeConnectivities1D(coord)
            [~,I] = sort(coord);
            connec = [I circshift(I,-1)];
            connec(end,:) = [];
        end

        % function connec = computeConnectivities2D(coord)
        %     DT = delaunayTriangulation(coord);
        %     connec = DT.ConnectivityList;
        % end

       
    end

end