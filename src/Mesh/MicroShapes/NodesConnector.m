classdef NodesConnector < handle

    properties (Access = private)
        nodes
        coord
        div
        theta
    end
    properties (Access = public)
        connec
    end
    methods (Access = public)
        function obj = NodesConnector(cParams)
            obj.init(cParams);
        end
        function computeConnections(obj)
            % obj.connec = delaunay(obj.coord);
            % if obj.nodes.vert == 6
            %     obj.deleteExtraElementsCaseA();
            % elseif obj.theta(2) ~= 90
            %     obj.deleteExtraElementsCaseB();
            % end
            if obj.nodes.vert == 4 && obj.theta(2) == 90
                obj.connec = obj.computeAlternatingConnections();
            else
                obj.connec = delaunay(obj.coord);
                if obj.nodes.vert == 6
                    obj.deleteExtraElementsCaseA();
                elseif obj.theta(2) ~= 90
                    obj.deleteExtraElementsCaseB();
                end
            end
        end
    end
    methods (Access = private)
        function init(obj,cParams)
            obj.nodes = cParams.nodes;
            obj.coord = cParams.coord;
            obj.theta = cParams.theta;
            obj.div = cParams.div;
        end
        function connec = computeAlternatingConnections(obj)
            n       = obj.div(:)';
            nodeId  = obj.computeNodeGrid(n);
            [i,j]   = ndgrid(1:n(1),1:n(2));
            n00     = nodeId(sub2ind(n+1,i,j));
            n10     = nodeId(sub2ind(n+1,i+1,j));
            n11     = nodeId(sub2ind(n+1,i+1,j+1));
            n01     = nodeId(sub2ind(n+1,i,j+1));
            useMain = mod(i(:)+j(:),2) == 0;
            mainA   = [n00(:),n10(:),n11(:)];
            mainB   = [n00(:),n11(:),n01(:)];
            antiA   = [n00(:),n10(:),n01(:)];
            antiB   = [n10(:),n11(:),n01(:)];
            connec  = [mainA(useMain,:);mainB(useMain,:);antiA(~useMain,:);antiB(~useMain,:)];
        end
        function nodeId = computeNodeGrid(obj,n)
            origin    = obj.coord(1,:);
            basis     = [obj.coord(2,:)-origin;obj.coord(4,:)-origin]';
            gridIndex = round((basis\(obj.coord-origin)')'.*n);
            nodeId    = zeros(n+1);
            position  = sub2ind(n+1,gridIndex(:,1)+1,gridIndex(:,2)+1);
            nodeId(position) = 1:size(obj.coord,1);
            if any(nodeId(:) == 0) || numel(unique(position)) ~= size(obj.coord,1)
                error('NodesConnector:InvalidGrid','Nodes do not form a structured grid.');
            end
        end
        function deleteExtraElementsCaseA(obj)
            cont = 1;
            rowsToDelete = [];
            for i = 1:size(obj.connec,1)
                found = zeros(1,3);
                elementNodes = obj.connec(i,:);
                for j = 1:size(obj.connec,2)
                    if elementNodes(j) < obj.nodes.bound+1
                        found(j) = found(j)+1;
                    end
                end
                if sum(found) == 3
                    rowsToDelete(cont,1) = i;
                    cont = cont+1;
                end
            end
            obj.connec(rowsToDelete,:) = [];
        end
        function deleteExtraElementsCaseB(obj)
            cont = 1;
            rowsToDelete = [];
            for i = 1:size(obj.connec,1)
                found = zeros(1,3);
                noDeletionA = zeros(1,3);
                noDeletionB = zeros(1,3);
                noDeletionC = zeros(1,3);
                noDeletionD = zeros(1,3);
                elementNodes = obj.connec(i,:);
                for j = 1:size(obj.connec,2)
                    if (elementNodes(j) < obj.nodes.bound+1)
                        found(j) = found(j)+1;
                        if (elementNodes(j) == 1) || (elementNodes(j) == obj.nodes.vert+1) || (elementNodes(j) == obj.nodes.bound)
                            noDeletionA(j) = noDeletionA(j)+1;
                        end
                        if (elementNodes(j) == 2) || (elementNodes(j) == obj.nodes.vert+obj.div(1)-1) || (elementNodes(j) == obj.nodes.vert+obj.div(1))
                            noDeletionB(j) = noDeletionB(j)+1;
                        end
                        if (elementNodes(j) == 3) || (elementNodes(j) == obj.nodes.vert+obj.div(1)+obj.div(2)-2) || (elementNodes(j) == obj.nodes.vert+obj.div(1)+obj.div(2)-1)
                            noDeletionC(j) = noDeletionC(j)+1;
                        end
                        if (elementNodes(j) == 4) || (elementNodes(j) == obj.nodes.vert+2*obj.div(1)+obj.div(2)-3) || (elementNodes(j) == obj.nodes.vert+2*obj.div(1)+obj.div(2)-2)
                            noDeletionD(j) = noDeletionD(j)+1;
                        end
                    end
                end
                if (sum(found) == 3) && (sum(noDeletionA) ~= 3) && (sum(noDeletionB) ~= 3) && (sum(noDeletionC) ~= 3) && (sum(noDeletionD) ~= 3)
                    rowsToDelete(cont,1) = i;
                    cont = cont+1;
                end
            end
            obj.connec(rowsToDelete,:) = [];
        end
    end
end