classdef HoleSidesSurrogate < handle

    properties (Access = private)
        model
    end

    methods (Access = public)

        function obj = HoleSidesSurrogate(model)
            obj.model = model;
        end

        function Y = computeOutputValues(obj,X)
            Y = obj.model.computeOutputValues(obj.mapInput(X));
        end

        function [Y,dY] = computeOutputValuesAndGradient(obj,X)
            [Y,dYcell] = obj.model.computeOutputValuesAndGradient(obj.mapInput(X));
            dY = pagemtimes(obj.inputJacobian(X),'transpose',dYcell,'none');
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
            m1    = X(:,1);
            m2    = X(:,2);
            a     = X(:,3);
            Xcell = [1 - m1.*m2, a, atan2(m1,m2)];
        end

        function J = inputJacobian(X)
            m1 = X(:,1);
            m2 = X(:,2);
            r2 = m1.^2 + m2.^2;
            n  = size(X,1);
            J  = zeros(3,3,n);
            J(1,1,:) = -m2;
            J(1,2,:) = -m1;
            J(2,3,:) = 1;
            J(3,1,:) =  m2./r2;
            J(3,2,:) = -m1./r2;
        end

    end

end