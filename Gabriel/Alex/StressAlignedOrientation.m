classdef StressAlignedOrientation < handle
    properties (Access = private)
        mesh
        aMin
        aMax
        initialA
        alignedPrincipal
        aElement
        stressElement
    end
    methods (Access = public)
        function obj = StressAlignedOrientation(cParams)
            obj.mesh             = cParams.mesh;
            obj.aMin             = cParams.aMin;
            obj.aMax             = cParams.aMax;
            obj.initialA         = cParams.initialA;
            obj.alignedPrincipal = cParams.alignedPrincipal;
            obj.aElement         = obj.initialA*ones(obj.mesh.nelem,1);
            obj.stressElement    = [];
        end
        function update(obj,stressFun)
            xV     = Quadrature.create(obj.mesh,2).posgp;
            nGauss = size(xV,2);
            sigma  = stressFun.evaluate(xV);
            if numel(sigma) ~= 4*nGauss*obj.mesh.nelem
                error('StressAlignedOrientation:UnexpectedStressSize','Expected a 2x2 stress per Gauss point and received an array of size [%s].',num2str(size(sigma)));
            end
            sigma             = mean(reshape(sigma,4,nGauss,[]),2);
            obj.stressElement = reshape(sigma([1,4,2],1,:),3,[])';
            obj.aElement      = obj.computeA(obj.stressElement,obj.aElement);
        end
        function f = getFunction(obj)
            s.operation = @(xV) repmat(reshape(obj.aElement,1,1,[]),[1,size(xV,2),1]);
            s.ndimf     = 1;
            s.mesh      = obj.mesh;
            f           = DomainFunction(s);
        end
        function a = getElementValues(obj)
            a = obj.aElement;
        end
        function a = computeNodalValues(obj)
            nNodes = obj.mesh.nnodes;
            a      = obj.initialA*ones(nNodes,1);
            if ~isempty(obj.stressElement)
                connec = obj.mesh.connec;
                weight = repmat(obj.computeElementAreas(),size(connec,2),1);
                stress = zeros(nNodes,3);
                for k = 1:3
                    stress(:,k) = accumarray(connec(:),weight.*repmat(obj.stressElement(:,k),size(connec,2),1),[nNodes,1]);
                end
                a = obj.computeA(stress,a);
            end
        end
        function f = computeClippedFraction(obj)
            f = mean(obj.aElement <= obj.aMin | obj.aElement >= obj.aMax);
        end
    end
    methods (Access = private)
        function a = computeA(obj,stress,previous)
            s11    = stress(:,1);
            s22    = stress(:,2);
            s12    = stress(:,3);
            radius = sqrt(((s11-s22)/2).^2 + s12.^2);
            switch obj.alignedPrincipal
                case 'max'
                    lambda = (s11+s22)/2 + radius;
                case 'min'
                    lambda = (s11+s22)/2 - radius;
                otherwise
                    error('StressAlignedOrientation:UnknownPrincipal','alignedPrincipal must be max or min.');
            end
            n      = [s12,lambda-s11];
            nOther = [lambda-s22,s12];
            useOther      = sum(nOther.^2,2) > sum(n.^2,2);
            n(useOther,:) = nOther(useOther,:);
            a             = n(:,2)./(n(:,1)+n(:,2));
            a(isnan(a))   = previous(isnan(a));
            a             = min(obj.aMax,max(obj.aMin,a));
        end
        function area = computeElementAreas(obj)
            coord  = obj.mesh.coord;
            connec = obj.mesh.connec;
            e1     = coord(connec(:,2),:) - coord(connec(:,1),:);
            e2     = coord(connec(:,3),:) - coord(connec(:,1),:);
            area   = abs(e1(:,1).*e2(:,2) - e1(:,2).*e2(:,1))/2;
        end
    end
end