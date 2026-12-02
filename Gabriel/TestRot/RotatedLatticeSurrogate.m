classdef RotatedLatticeSurrogate < handle

    properties (Access = private)
        model
    end

    methods (Access = public)

        function obj = RotatedLatticeSurrogate(model)
            obj.model = model;
        end

        function Y = computeOutputValues(obj,X)
            Y0 = obj.model.computeOutputValues(obj.mapInput(X));
            [R,~] = obj.rotationMatrices(X(:,3));
            C  = obj.componentsToTensor(Y0);
            Y  = obj.tensorToComponents(obj.rotate(C,R,R,R,R));
        end

        function [Y,dY] = computeOutputValuesAndGradient(obj,X)
            [Y0,dY0] = obj.model.computeOutputValuesAndGradient(obj.mapInput(X));
            [R,dR]   = obj.rotationMatrices(X(:,3));
            n  = size(X,1);
            C  = obj.componentsToTensor(Y0);
            Y  = obj.tensorToComponents(obj.rotate(C,R,R,R,R));
            dY = zeros(3,6,n);
            dY(1,:,:) = reshape(obj.tensorToComponents(obj.rotate( ...
                obj.componentsToTensor(squeeze(dY0(1,:,:))'),R,R,R,R))',1,6,n);
            dY(2,:,:) = reshape(obj.tensorToComponents(obj.rotate( ...
                obj.componentsToTensor(squeeze(dY0(3,:,:))'),R,R,R,R))',1,6,n);
            dCalpha = obj.rotate(C,dR,R,R,R) + obj.rotate(C,R,dR,R,R) ...
                    + obj.rotate(C,R,R,dR,R) + obj.rotate(C,R,R,R,dR);
            dY(3,:,:) = reshape(obj.tensorToComponents(dCalpha)',1,6,n);
        end

        function dY = computeGradient(obj,X)
            [~,dY] = obj.computeOutputValuesAndGradient(X);
        end

        function E = computeError(obj,X,Y)
            E = norm(obj.computeOutputValues(X)-Y,'fro')/max(norm(Y,'fro'),eps);
        end

    end

    methods (Access = private, Static)

        function Xcell = mapInput(X)
            rho   = X(:,1);
            t     = X(:,2);
            Xcell = [rho, zeros(size(rho)), t];
        end

        function [R,dR] = rotationMatrices(alpha)
            n  = numel(alpha);
            c  = reshape(cos(alpha),1,1,n);
            s  = reshape(sin(alpha),1,1,n);
            R  = [c, -s; s, c];
            dR = [-s, -c; c, -s];
        end

        function C = componentsToTensor(Y)
            n = size(Y,1);
            C = zeros(2,2,2,2,n);
            C(1,1,1,1,:) = Y(:,1);
            C(2,2,2,2,:) = Y(:,2);
            C(1,1,2,2,:) = Y(:,3);
            C(2,2,1,1,:) = Y(:,3);
            C(1,1,1,2,:) = Y(:,4);
            C(1,1,2,1,:) = Y(:,4);
            C(1,2,1,1,:) = Y(:,4);
            C(2,1,1,1,:) = Y(:,4);
            C(2,2,1,2,:) = Y(:,5);
            C(2,2,2,1,:) = Y(:,5);
            C(1,2,2,2,:) = Y(:,5);
            C(2,1,2,2,:) = Y(:,5);
            C(1,2,1,2,:) = Y(:,6);
            C(1,2,2,1,:) = Y(:,6);
            C(2,1,1,2,:) = Y(:,6);
            C(2,1,2,1,:) = Y(:,6);
        end

        function Y = tensorToComponents(C)
            Y = [squeeze(C(1,1,1,1,:)), squeeze(C(2,2,2,2,:)), squeeze(C(1,1,2,2,:)), ...
                 squeeze(C(1,1,1,2,:)), squeeze(C(2,2,1,2,:)), squeeze(C(1,2,1,2,:))];
        end

        function Cr = rotate(C,R1,R2,R3,R4)
            n  = size(C,5);
            Cr = zeros(2,2,2,2,n);
            for i = 1:2
                for j = 1:2
                    for k = 1:2
                        for l = 1:2
                            acc = zeros(1,1,1,1,n);
                            for p = 1:2
                                for q = 1:2
                                    for r = 1:2
                                        for s = 1:2
                                            acc = acc + reshape( ...
                                                squeeze(R1(i,p,:)).*squeeze(R2(j,q,:)).* ...
                                                squeeze(R3(k,r,:)).*squeeze(R4(l,s,:)).* ...
                                                squeeze(C(p,q,r,s,:)),1,1,1,1,n);
                                        end
                                    end
                                end
                            end
                            Cr(i,j,k,l,:) = acc;
                        end
                    end
                end
            end
        end

    end

end