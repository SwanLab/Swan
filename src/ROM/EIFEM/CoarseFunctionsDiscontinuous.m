classdef CoarseFunctionsDiscontinuous < handle

    properties (Access = private)
        patches  % cell array of boundary meshes
        ndim
        order
        solidNodes % (optional, 2D) cell, one entry per patch
    end

    methods (Access = public)

        function obj = CoarseFunctionsDiscontinuous(cParams)
            obj.init(cParams);
        end

        function [f, patchId] = compute(obj)
            nPatch = numel(obj.patches);
            fP     = cell(1, nPatch);
            idP    = cell(1, nPatch);
            for p = 1:nPatch
                if obj.useSolidSegments(p)
                    fP{p} = obj.createSolidSegmentFunctions(obj.patches{p}, obj.solidNodes{p});
                else
                    fP{p} = obj.createPatchFunctions(obj.patches{p});
                end
                idP{p} = p*ones(1, numel(fP{p}));
            end
            f       = [fP{:}];
            patchId = [idP{:}];
        end

        function [f, patchId] = getAnalytical(obj)
            [fH, patchId] = obj.compute();
            f = cell(1, numel(fH));
            for i = 1:numel(fH)
                f{i} = AnalyticalFunction.create(fH{i}, obj.patches{patchId(i)});
            end
        end

    end

    methods (Access = private)

        function init(obj, cParams)
            obj.order = 1;
            if isfield(cParams, 'order'), obj.order = cParams.order; end
            if isfield(cParams, 'solidNodes'), obj.solidNodes = cParams.solidNodes; end
            obj.createPatches(cParams.mesh);
            obj.ndim = obj.patches{1}.ndim;
        end

        function createPatches(obj, mesh)
            if ~iscell(mesh), mesh = {struct('mesh', mesh)}; end
            obj.patches  = cellfun(@(b) b.mesh, mesh(:)', 'UniformOutput', false);
        end

        function f = createPatchFunctions(obj, mesh)
            [x0, h, axes] = obj.computeLocalFrame(mesh);
            nodes = obj.computeTensorNodes(numel(axes));
            xi    = linspace(-1, 1, obj.order + 1);
            nNode = size(nodes, 1);
            f     = cell(1, nNode*obj.ndim);
            n     = 1;
            for a = 1:nNode
                N = @(x) CoarseFunctionsDiscontinuous.evaluateShape(x, xi, nodes(a,:), axes, x0, h);
                for c = 1:obj.ndim
                    f{n} = CoarseFunctionsDiscontinuous.createVectorFunction(N, c, obj.ndim);
                    n    = n + 1;
                end
            end
        end

        function [x0, h, axes] = computeLocalFrame(obj, mesh)
            coord = mesh.coord(:, 1:obj.ndim);
            xMax  = max(coord, [], 1);
            xMin  = min(coord, [], 1);
            x0    = (xMax + xMin)/2;
            h     = (xMax - xMin)/2;
            axes  = find(h > 1e-12*max(h));
            nExpected = obj.ndim - 1;
            if numel(axes) ~= nExpected
                error('CoarseFunctions:patch', ['Discontinuous patch must span %d axis-aligned ' ...
                    'directions, found %d.'], nExpected, numel(axes));
            end
        end

        function itIs = useSolidSegments(obj, p)
            itIs = ~isempty(obj.solidNodes) && obj.ndim == 2;
            if itIs && numel(obj.solidNodes) ~= numel(obj.patches)
                error('CoarseFunctions:solidNodes', 'One solidNodes entry per patch is required.');
            end
            itIs = itIs && ~isempty(obj.solidNodes{p});
        end

        function f = createSolidSegmentFunctions(obj, mesh, solidNodes)
            [~, dir] = max(max(mesh.coord) - min(mesh.coord)); % side direction
            sMin = min(mesh.coord(:,dir));
            sMax = max(mesh.coord(:,dir));
            ext  = mesh.coord(solidNodes, dir)';               % solid/weak transitions
            g    = obj.createSolidSegmentBasis(ext, sMin, sMax);
            f    = cell(1, numel(g)*obj.ndim);
            n    = 1;
            for i = 1:numel(g)
                N = @(x) g{i}(x(dir,:,:));
                for c = 1:obj.ndim
                    f{n} = CoarseFunctionsDiscontinuous.createVectorFunction(N, c, obj.ndim);
                    n    = n + 1;
                end
            end
        end

        function g = createSolidSegmentBasis(obj, ext, sMin, sMax)
            tol = 1e-10 * (sMax - sMin);
            ext = CoarseFunctionsDiscontinuous.mergeCoincidentPoints(sort(ext), tol);
            if mod(numel(ext), 2) ~= 0
                error('CoarseFunctions: odd number of solid/weak transition points on a boundary.');
            end
            bp = unique([sMin, ext, sMax]); % all breakpoints along the side
            xi = linspace(-1, 1, obj.order + 1);
            g  = {};
            for iSeg = 1:numel(ext)/2
                a = ext(2*iSeg - 1);
                b = ext(2*iSeg);
                left  = max(bp(bp < a - tol)); if isempty(left),  left  = a; end
                right = min(bp(bp > b + tol)); if isempty(right), right = b; end
                for i = 1:obj.order + 1
                    g{end+1} = @(s) CoarseFunctionsDiscontinuous.solidSegmentShape(s, a, b, left, right, xi, i); %#ok<AGROW>
                end
            end
        end

        function nodes = computeTensorNodes(obj, nAxes)
            % Multi-indices (rows) of the Lagrange nodes used on a patch.
            nodes = obj.getAllTensorNodes(obj.order, nAxes);
        end

    end

    methods (Access = private, Static)

        function N = evaluateShape(x, xi, idx, axes, x0, h)
            N = ones(size(x(1,:,:)));
            for d = 1:numel(axes)
                ax = axes(d);
                s  = (x(ax,:,:) - x0(ax)) / h(ax);
                N  = N .* CoarseFunctionsDiscontinuous.lagrangeBasis(s, xi, idx(d));
            end
        end

        function f = createVectorFunction(N, c, ndim)
            e    = zeros(ndim, 1);
            e(c) = 1;
            f    = @(x) e .* N(x);
        end

        function v = solidSegmentShape(s, a, b, left, right, xi, i)
            v  = zeros(size(s));
            in = s >= a & s <= b;
            t  = 2*(s(in) - a)/(b - a) - 1;
            v(in) = CoarseFunctionsDiscontinuous.lagrangeBasis(t, xi, i);
            if i == 1 && left < a                 % ramp into the weak zone on the left
                m = s >= left & s < a;
                v(m) = (s(m) - left)/(a - left);
            end
            if i == numel(xi) && right > b        % ramp into the weak zone on the right
                m = s > b & s <= right;
                v(m) = (right - s(m))/(right - b);
            end
        end

        function ext = mergeCoincidentPoints(ext, tol)
            k = 1;
            while k < numel(ext)
                if ext(k+1) - ext(k) < tol
                    ext(k:k+1) = [];
                else
                    k = k + 1;
                end
            end
        end

        function val = lagrangeBasis(s, nodes, i)
            val = ones(size(s));
            for j = 1:length(nodes)
                if j ~= i
                    val = val .* (s - nodes(j)) / (nodes(i) - nodes(j));
                end
            end
        end

        function nodes = getAllTensorNodes(order, nAxes)
            % All (order+1)^nAxes multi-indices, last index varying fastest.
            g = cell(1, nAxes);
            [g{:}] = ndgrid(1:order+1);
            nodes  = fliplr(reshape(cat(nAxes+1, g{:}), [], nAxes));
        end

    end

end
