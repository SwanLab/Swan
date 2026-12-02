classdef QuarterTurnParallelogramSurrogate < handle

    properties (Access = private)
        model
    end

    methods (Access = public)

        function obj = QuarterTurnParallelogramSurrogate(model)
            obj.model = model;
        end

        function Y = computeOutputValues(obj,X)
            Y0 = obj.model.computeOutputValues(obj.mapInput(X));
            [R,~] = obj.turnMatrices(X(:,2));
            C  = obj.componentsToTensor(Y0);
            Y  = obj.tensorToComponents(obj.rotate(C,R,R,R,R));
        end

        function [Y,dY] = computeOutputValuesAndGradient(obj,X)
            [Y0,dY0] = obj.model.computeOutputValuesAndGradient(obj.mapInput(X));
            [R,dR]   = obj.turnMatrices(X(:,2));
            n  = size(X,1);
            C  = obj.componentsToTensor(Y0);
            Y  = obj.tensorToComponents(obj.rotate(C,R,R,R,R));
            dY = zeros(4,6,n);
            dY(1,:,:) = reshape(obj.tensorToComponents(obj.rotate( ...
                obj.componentsToTensor(reshape(dY0(1,:,:),6,n)'),R,R,R,R))',1,6,n);
            dCturn = obj.rotate(C,dR,R,R,R) + obj.rotate(C,R,dR,R,R) ...
                   + obj.rotate(C,R,R,dR,R) + obj.rotate(C,R,R,R,dR);
            dY(2,:,:) = reshape(obj.tensorToComponents(dCturn)',1,6,n);
            dY(3,:,:) = reshape(obj.tensorToComponents(obj.rotate( ...
                obj.componentsToTensor(reshape(dY0(2,:,:),6,n)'),R,R,R,R))',1,6,n);
            dY(4,:,:) = reshape(obj.tensorToComponents(obj.rotate( ...
                obj.componentsToTensor(reshape(dY0(3,:,:),6,n)'),R,R,R,R))',1,6,n);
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
            Xcell = X(:,[1,3,4]);
        end

        function [T,dT] = turnMatrices(a)
            n  = numel(a);
            a  = reshape(a,1,1,n);
            b  = 1-a;
            k  = 1./sqrt(a.^2+b.^2);
            k3 = k.^3;
            T  = k.*[b, -a; a, b];
            dT = k3.*[-a, -b; b, -a];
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