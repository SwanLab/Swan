classdef CoarseFunctionsContinuousWeak < handle

    properties (Access = private)
        mesh        % closed outer boundary (single patch)
        coarseCoord % [n x 2] coarse nodes, on the boundary of the box
        xMin
        xMax
        sNodes      % position of the coarse nodes along the perimeter
        perimeter
    end

    methods (Access = public)

        function obj = CoarseFunctionsContinuousWeak(cParams)
            obj.init(cParams);
            obj.computeNodes();
        end

        function [f, patchId] = compute(obj)
            nNode = numel(obj.sNodes);
            f     = cell(1, 2*nNode);
            for i = 1:nNode
                for c = 1:2
                    e    = zeros(2,1);
                    e(c) = 1;
                    f{2*(i-1) + c} = @(x) e .* obj.evaluateHat(x, i);
                end
            end
            patchId = ones(1, 2*nNode);
        end

        function [f, patchId] = getAnalytical(obj)
            [fH, patchId] = obj.compute();
            f = cellfun(@(h) AnalyticalFunction.create(h, obj.mesh), fH, 'UniformOutput', false);
        end

        function coord = getCoarseCoord(obj)
            coord = obj.coarseCoord;   % sorted counter-clockwise
        end

    end

    methods (Access = private)

        function init(obj, cParams)
            obj.mesh = cParams.mesh{1}.mesh;
            if obj.mesh.ndim ~= 2 || cParams.order ~= 1
                error('CoarseFunctionsContinuousWeak: only available in 2D and order 1.');
            end
            obj.coarseCoord = cParams.coarseCoord;
            obj.xMin      = min(obj.mesh.coord);
            obj.xMax      = max(obj.mesh.coord);
            obj.perimeter = 2*sum(obj.xMax - obj.xMin);
        end

        function computeNodes(obj)
            s          = obj.computePerimeterPosition(obj.coarseCoord');
            [~, order] = sort(s);                      % counter-clockwise
            obj.sNodes      = s(order)';
            obj.coarseCoord = obj.coarseCoord(order,:);
        end

        function s = computePerimeterPosition(obj, x)
            L  = obj.xMax - obj.xMin;
            dx = x(1,:,:) - obj.xMin(1);
            dy = x(2,:,:) - obj.xMin(2);
            [~, side] = min(abs(cat(1, dy, dx - L(1), dy - L(2), dx)), [], 1);
            s = (side == 1).*dx                       + (side == 2).*(L(1) + dy) + ...
                (side == 3).*(2*L(1) + L(2) - dx)     + (side == 4).*(obj.perimeter - dy);
        end

        function N = evaluateHat(obj, x, i)
            hat = double(1:numel(obj.sNodes) == i)';
            s   = obj.computePerimeterPosition(x);
            P   = obj.perimeter;                       % closed boundary: periodic
            N   = interp1([obj.sNodes(end)-P; obj.sNodes; obj.sNodes(1)+P], [hat(end); hat; hat(1)], s(:));
            N   = reshape(N, size(s));
        end

    end

end
