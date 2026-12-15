classdef CoarseFunctions < handle
    % Coarse (interface) functions prescribed as Dirichlet data on the
    % boundary of a subdomain.
    %
    % Continuous and discontinuous bases are built by the same algorithm.
    % The boundary is split into "patches" (boundary meshes). On each patch
    % the functions are vector-valued tensor-product Lagrange polynomials
    %
    %     f_{a,c}(x) = N_a(xi(x)) e_c,   N_a = prod_{d in active} L_{a_d}(xi_d),
    %
    % where xi maps the bounding box of the patch onto [-1,1]^nActive and the
    % active axes are the non-degenerate directions of that box.
    %
    %   Continuous   : 1 patch = outer boundary of the box (closed surface;
    %                  see Mesh.createBoxBoundaryMesh).
    %                  All ndim axes are active; tensor nodes strictly inside
    %                  the box are dropped, since their shape functions
    %                  vanish on the boundary.
    %   Discontinuous: 1 patch per boundary face. The ndim-1 in-face axes are
    %                  active; every tensor node is kept and each function is
    %                  supported on its own face only.
    %
    % Ordering of the output: patch -> node -> component.

    properties (Access = private)
        patches  % cell array of boundary meshes
        isClosed % true if the single patch is the whole boundary of a box
        ndim
        order
        type     % 'Continuous' / 'Discontinuous'
    end

    methods (Access = public)

        function obj = CoarseFunctions(cParams)
            obj.init(cParams);
        end

        function [f, patchId] = compute(obj)
            nPatch = numel(obj.patches);
            fP     = cell(1, nPatch);
            idP    = cell(1, nPatch);
            for p = 1:nPatch
                fP{p}  = obj.createPatchFunctions(obj.patches{p});
                idP{p} = p*ones(1, numel(fP{p}));
            end
            f       = [fP{:}];
            patchId = [idP{:}];
        end

        function f = getAnalytical(obj)
            [fH, patchId] = obj.compute();
            f = cell(1, numel(fH));
            for i = 1:numel(fH)
                f{i} = AnalyticalFunction.create(fH{i}, obj.patches{patchId(i)});
            end
        end

    end

    methods (Access = private)

        function init(obj, cParams)
            obj.type  = 'Discontinuous';
            obj.order = 1;
            if isfield(cParams, 'type')
                obj.type = validatestring(cParams.type, {'Continuous', 'Discontinuous'});
            end
            if isfield(cParams, 'order'), obj.order = cParams.order; end
            obj.createPatches(cParams.mesh);
            obj.ndim = obj.patches{1}.ndim;
        end

        function createPatches(obj, mesh)
            % mesh: a cell of BoundaryMesh (as createBoxBoundaryMesh /
            % createBoundaryMesh return) or a single boundary mesh.
            if ~iscell(mesh), mesh = {struct('mesh', mesh)}; end
            obj.patches  = cellfun(@(b) b.mesh, mesh(:)', 'UniformOutput', false);
            obj.isClosed = strcmp(obj.type, 'Continuous');
            if obj.isClosed && numel(obj.patches) ~= 1
                error('CoarseFunctions:patch', ...
                    'Continuous coarse functions need a single (outer) boundary patch, got %d.', ...
                    numel(obj.patches));
            end
        end

        function f = createPatchFunctions(obj, mesh)
            [x0, h, axes] = obj.computeLocalFrame(mesh);
            nodes = obj.computeTensorNodes(numel(axes));
            xi    = linspace(-1, 1, obj.order + 1);
            nNode = size(nodes, 1);
            f     = cell(1, nNode*obj.ndim);
            n     = 1;
            for a = 1:nNode
                N = @(x) CoarseFunctions.evaluateShape(x, xi, nodes(a,:), axes, x0, h);
                for c = 1:obj.ndim
                    f{n} = CoarseFunctions.createVectorFunction(N, c, obj.ndim);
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
            nExpected = obj.ndim - ~obj.isClosed;
            if numel(axes) ~= nExpected
                error('CoarseFunctions:patch', ['%s patch must span %d axis-aligned ' ...
                    'directions, found %d.'], obj.type, nExpected, numel(axes));
            end
        end

        function nodes = computeTensorNodes(obj, nAxes)
            % Multi-indices (rows) of the Lagrange nodes used on a patch.
            if obj.isClosed
                nodes = obj.getBoundaryTensorNodes(obj.order, nAxes);
            else
                nodes = obj.getAllTensorNodes(obj.order, nAxes);
            end
        end

    end

    methods (Access = private, Static)

        function N = evaluateShape(x, xi, idx, axes, x0, h)
            N = ones(size(x(1,:,:)));
            for d = 1:numel(axes)
                ax = axes(d);
                s  = (x(ax,:,:) - x0(ax)) / h(ax);
                N  = N .* CoarseFunctions.lagrangeBasis(s, xi, idx(d));
            end
        end

        function f = createVectorFunction(N, c, ndim)
            e    = zeros(ndim, 1);
            e(c) = 1;
            f    = @(x) e .* N(x);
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

        function nodes = getBoundaryTensorNodes(order, nAxes)
            % Multi-indices lying on the boundary of the box. The ordering is
            % a convention the coarse dofs rely on downstream, so it is kept:
            %  2D: counter-clockwise loop starting at (1,1).
            %  3D: vertices, edges, face interiors.
            switch nAxes
                case 2
                    nodes = CoarseFunctions.getBoundaryNodes2D(order);
                case 3
                    nodes = CoarseFunctions.getBoundaryNodes3D(order);
            end
        end

        function bn = getBoundaryNodes2D(order)
            k = order + 1;
            bn = [(1:k)',          ones(k,1);
                  k*ones(k-1,1),   (2:k)';
                  (k-1:-1:1)',     k*ones(k-1,1);
                  ones(k-2,1),     (k-1:-1:2)'];
        end

        function bn = getBoundaryNodes3D(order)
            k  = order + 1;
            bn = [1 1 1; k 1 1; k k 1; 1 k 1; 1 1 k; k 1 k; k k k; 1 k k];
            if order == 1, return; end

            t = (2:k-1)';
            r = flipud(t);
            o = ones(size(t));
            % 12 edges: bottom, top, vertical
            bn = [bn;
                  t o o; k*o t o; r k*o o; o r o;
                  t o k*o; k*o t k*o; r k*o k*o; o r k*o;
                  o o t; k*o o t; k*o k*o t; o k*o t];
            % face interiors: z=1, z=k, y=1, y=k, x=1, x=k
            [I, J] = ndgrid(t, t);   % first index fastest
            I = I(:); J = J(:); c = ones(size(I));
            bn = [bn;
                  I J c; I J k*c;
                  I c J; I k*c J;
                  c I J; k*c I J];
        end

    end

end
