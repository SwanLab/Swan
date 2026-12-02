classdef LatticeCholeskySurrogate < handle

    properties (Access = private)
        network
        inputNames
    end

    methods (Access = public)

        function obj = LatticeCholeskySurrogate(cParams)
            obj.network    = cParams.network;
            obj.inputNames = cParams.inputNames;
        end

        function Y = computeOutputValues(obj,X)
            Z = obj.network.computeOutputValues(X);
            Y = obj.computeComponents(X,Z);
        end

        function [Y,dY] = computeOutputValuesAndGradient(obj,X)
            [Z,J]  = obj.network.computeOutputValuesAndGradient(X);
            l      = obj.computeFactorEntries(Z);
            [c,dc] = obj.computeUnitComponents(l);
            [r,dr] = obj.computeDensity(X);
            Y      = r.*c;
            dldZ   = [l(:,1:3),ones(size(l,1),3)];
            dcdZ   = dc.*permute(dldZ,[1,3,2]);
            dcdX   = pagemtimes(J,permute(dcdZ,[3,2,1]));
            dY     = permute(dr,[2,3,1]).*permute(c,[3,2,1]) + permute(r,[3,2,1]).*dcdX;
        end

        function dY = computeGradient(obj,X)
            [~,dY] = obj.computeOutputValuesAndGradient(X);
        end

        function Y = computeComponents(obj,X,Z)
            l = obj.computeFactorEntries(Z);
            c = obj.computeUnitComponents(l);
            r = obj.computeDensity(X);
            Y = r.*c;
        end

    end

    methods (Access = public, Static)

        function Z = computeFactors(C,rho)
            M11 = C(:,1)./rho;
            M22 = C(:,2)./rho;
            M12 = C(:,3)./rho;
            M13 = sqrt(2)*C(:,4)./rho;
            M23 = sqrt(2)*C(:,5)./rho;
            M33 = 2*C(:,6)./rho;
            l11 = sqrt(M11);
            l21 = M12./l11;
            l31 = M13./l11;
            l22 = sqrt(M22 - l21.^2);
            l32 = (M23 - l21.*l31)./l22;
            l33 = sqrt(M33 - l31.^2 - l32.^2);
            Z   = [log(l11),log(l22),log(l33),l21,l31,l32];
            if ~isreal(Z) || any(~isfinite(Z(:)))
                error('LatticeCholeskySurrogate:NotPositiveDefinite', ...
                    'Some tensors of the dataset are not positive definite.');
            end
        end

    end

    methods (Access = private)

        function [r,dr] = computeDensity(obj,X)
            n = size(X,1);
            if strcmp(obj.inputNames{1},'rho')
                r  = X(:,1);
                dr = [ones(n,1),zeros(n,size(X,2)-1)];
            else
                r  = 1 - X(:,1).*X(:,2);
                dr = [-X(:,2),-X(:,1),zeros(n,size(X,2)-2)];
            end
        end

        function l = computeFactorEntries(~,Z)
            l = [exp(Z(:,1:3)),Z(:,4:6)];
        end

        function [c,dc] = computeUnitComponents(~,l)
            k   = 1/sqrt(2);
            l11 = l(:,1);
            l22 = l(:,2);
            l33 = l(:,3);
            l21 = l(:,4);
            l31 = l(:,5);
            l32 = l(:,6);
            c = [l11.^2, l21.^2 + l22.^2, l11.*l21, k*l11.*l31, k*(l21.*l31 + l22.*l32), (l31.^2 + l32.^2 + l33.^2)/2];
            dc = zeros(size(l,1),6,6);
            dc(:,1,1) = 2*l11;
            dc(:,2,2) = 2*l22;
            dc(:,2,4) = 2*l21;
            dc(:,3,1) = l21;
            dc(:,3,4) = l11;
            dc(:,4,1) = k*l31;
            dc(:,4,5) = k*l11;
            dc(:,5,2) = k*l32;
            dc(:,5,4) = k*l31;
            dc(:,5,5) = k*l21;
            dc(:,5,6) = k*l22;
            dc(:,6,3) = l33;
            dc(:,6,5) = l31;
            dc(:,6,6) = l32;
        end

    end

end