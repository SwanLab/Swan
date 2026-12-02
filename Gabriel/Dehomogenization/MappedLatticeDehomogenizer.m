classdef MappedLatticeDehomogenizer < handle
    properties (Access = private)
        design
        epsilon
        elementsPerCell
        minimumElementsPerWall
        rhoVoid
        mesh
        fields
        sides
        transformation
        parameterNames
        designMap
        mapResidual
        elementResidual
        levelSet
        uMesh
    end
    methods (Access = public)
        function obj = MappedLatticeDehomogenizer(cParams)
            obj.init(cParams);
            obj.createMesh();
            obj.computeDesignMap();
            obj.interpolateFields();
            obj.createLevelSet();
            obj.createUnfittedMesh();
        end
        function plot(obj)
            figure
            obj.uMesh.plot();
            axis equal off
        end
        function v = computeVolumeFraction(obj)
            chi      = CharacteristicFunction.create(obj.uMesh);
            sF.trial = LagrangianFunction.create(obj.mesh,1,'P1');
            sF.mesh  = obj.mesh;
            dens     = FilterLump(sF).compute(chi,2);
            v        = Integrator.compute(dens,obj.mesh,2)/obj.mesh.computeVolume();
        end
        function v = computeTargetVolumeFraction(obj)
            rho = obj.fields.rho;
            rho(rho < obj.rhoVoid) = 0;
            f = LagrangianFunction.create(obj.mesh,1,'P1');
            f.setFValues(rho);
            v = Integrator.compute(f,obj.mesh,2)/obj.mesh.computeVolume();
        end
        function v = computeRepresentableVolumeFraction(obj)
            rho = 1 - obj.sides(:,1).*obj.sides(:,2);
            f = LagrangianFunction.create(obj.mesh,1,'P1');
            f.setFValues(rho);
            v = Integrator.compute(f,obj.mesh,2)/obj.mesh.computeVolume();
        end
        function [residual,perElement] = computeMapResidual(obj)
            residual   = obj.mapResidual;
            perElement = obj.elementResidual;
        end
        function ls = getLevelSet(obj)
            ls = obj.levelSet;
        end
        function m = getMesh(obj)
            m = obj.mesh;
        end
    end
    methods (Access = private)
        function init(obj,cParams)
            obj.design          = load(cParams.designFile);
            obj.epsilon         = cParams.epsilon;
            obj.elementsPerCell = cParams.elementsPerCell;
            obj.rhoVoid         = 1 - obj.design.mU^2;
            obj.minimumElementsPerWall = 1;
            if isfield(cParams,'minimumElementsPerWall')
                obj.minimumElementsPerWall = cParams.minimumElementsPerWall;
            end
            obj.transformation = cParams.transformation;
            obj.parameterNames = {'a'};
            if isfield(cParams,'parameterNames')
                obj.parameterNames = cParams.parameterNames;
            end
        end
        function createMesh(obj)
            coord      = obj.design.coord;
            domainSize = max(coord) - min(coord);
            nCells     = round(domainSize/obj.epsilon);
            nDiv       = nCells*obj.elementsPerCell;
            obj.mesh   = TriangleMesh(domainSize(1),domainSize(2),nDiv(1),nDiv(2));
        end
        function interpolateFields(obj)
            coord  = obj.design.coord;
            connec = obj.design.connec;
            x      = obj.mesh.coord;
            TR     = triangulation(connec,coord);
            [element,baricentric] = pointLocation(TR,x);
            inside  = ~isnan(element);
            nearest = nearestNeighbor(TR,x(~inside,:));
            nodalFields = struct('rho',obj.design.rho,'xi',obj.design.xi, ...
                'map1',obj.designMap(:,1),'map2',obj.designMap(:,2));
            names   = fieldnames(nodalFields);
            for k = 1:numel(names)
                nodal = nodalFields.(names{k});
                value = zeros(size(x,1),1);
                value(inside)  = sum(baricentric(inside,:).*nodal(connec(element(inside),:)),2);
                value(~inside) = nodal(nearest);
                obj.fields.(names{k}) = value;
            end
        end
        function createLevelSet(obj)
            rho = obj.fields.rho;
            xi  = obj.fields.xi;
            cell = [obj.fields.map1,obj.fields.map2]/obj.epsilon;
            cell = cell - floor(cell) - 0.5;
            phi1 = cell(:,1);
            phi2 = cell(:,2);
            m0   = sqrt(1-rho);
            r    = sqrt(tan(xi));
            m1   = m0.*r;
            m2   = m0./r;
            % psi  = max(abs(phi1)./(m1/2),abs(phi2)./(m2/2)) - 1;
            % psi(rho < obj.rhoVoid) = -1;
            isWall1 = obj.isWallResolvable(m1);
            isWall2 = obj.isWallResolvable(m2);
            term1   = zeros(size(m1));
            term2   = zeros(size(m2));
            term1(isWall1) = abs(phi1(isWall1))./(m1(isWall1)/2);
            term2(isWall2) = abs(phi2(isWall2))./(m2(isWall2)/2);
            psi = max(term1,term2) - 1;
            m1(~isWall1) = 1;
            m2(~isWall2) = 1;
            obj.sides    = [m1,m2];
            obj.levelSet = LagrangianFunction.create(obj.mesh,1,'P1');
            obj.levelSet.setFValues(psi);
        end
        function computeDesignMap(obj)
            coord  = obj.design.coord;
            connec = obj.design.connec;
            nNodes = size(coord,1);
            nElem  = size(connec,1);
            x  = reshape(coord(connec,1),nElem,3);
            y  = reshape(coord(connec,2),nElem,3);
            b  = [y(:,2)-y(:,3), y(:,3)-y(:,1), y(:,1)-y(:,2)];
            c  = [x(:,3)-x(:,2), x(:,1)-x(:,3), x(:,2)-x(:,1)];
            area2 = x(:,1).*b(:,1) + x(:,2).*b(:,2) + x(:,3).*b(:,3);
            dNdx  = b./area2;
            dNdy  = c./area2;
            nParams = numel(obj.parameterNames);
            params  = zeros(nElem,nParams);
            for p = 1:nParams
                nodal = obj.design.(obj.parameterNames{p});
                params(:,p) = mean(reshape(nodal(connec),nElem,3),2);
            end
            rhoElem = mean(reshape(obj.design.rho(connec),nElem,3),2);
            weight  = (rhoElem + 1e-3).*abs(area2)/2;
            target  = zeros(nElem,2,2);
            for e = 1:nElem
                target(e,:,:) = obj.transformation.computeInverse(params(e,:));
            end
            K = sparse(nNodes,nNodes);
            F = zeros(nNodes,2);
            for i = 1:3
                for j = 1:3
                    K = K + sparse(connec(:,i),connec(:,j), ...
                        weight.*(dNdx(:,i).*dNdx(:,j) + dNdy(:,i).*dNdy(:,j)),nNodes,nNodes);
                end
                for k = 1:2
                    F(:,k) = F(:,k) + accumarray(connec(:,i), ...
                        weight.*(dNdx(:,i).*target(:,k,1) + dNdy(:,i).*target(:,k,2)),[nNodes,1]);
                end
            end
            free = 2:nNodes;
            map  = zeros(nNodes,2);
            map(free,:)   = K(free,free)\F(free,:);
            obj.designMap = map;
            difference    = zeros(nElem,1);
            reference     = zeros(nElem,1);
            for k = 1:2
                values     = reshape(map(connec,k),nElem,3);
                mapGradient = [sum(values.*dNdx,2),sum(values.*dNdy,2)];
                difference = difference + sum((mapGradient - [target(:,k,1),target(:,k,2)]).^2,2);
                reference  = reference + target(:,k,1).^2 + target(:,k,2).^2;
            end
            obj.elementResidual = sqrt(difference./reference);
            obj.mapResidual     = sqrt(sum(weight.*difference)/sum(weight.*reference));
        end
        function is = isWallResolvable(obj,m)
            is = (1 - m)*obj.elementsPerCell >= obj.minimumElementsPerWall;
        end
        function createUnfittedMesh(obj)
            s.backgroundMesh = obj.mesh;
            s.boundaryMesh   = obj.mesh.createBoundaryMesh();
            obj.uMesh = UnfittedMesh(s);
            obj.uMesh.compute(-obj.levelSet.fValues);
        end
    end
end