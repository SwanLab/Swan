classdef AggregationAMG < handle
    % Smoothed-aggregation algebraic multigrid for an SPD sparse matrix A, used as a V-cycle
    % preconditioner (symmetric Gauss-Seidel smoothing, so PCG applies). Setup once, then
    %   x = amg.solve(b,x0,tol)       (PCG, warm-started at x0)

    properties (GetAccess = public, SetAccess = private)
        nLevels
        lastIter
    end

    properties (Access = private)
        A
        P
        L
        U
        coarseSolver
        theta = 0.08
        nCoarse = 400
    end

    methods (Access = public)

        function obj = AggregationAMG(A)
            obj.setup(A);
        end

        function x = solve(obj,b,x0,tol)
            [x,~,~,obj.lastIter] = pcg(obj.A{1},b,tol,200,@(r) obj.vcycle(1,r),[],x0);
        end

        function x = vcycle(obj,l,b)
            if l == obj.nLevels
                x = obj.coarseSolver\b;
                return
            end
            Al = obj.A{l};
            x  = obj.L{l}\b;                                   % forward Gauss-Seidel
            r  = b - Al*x;
            x  = x + obj.P{l}*obj.vcycle(l+1,obj.P{l}'*r);
            x  = x + obj.U{l}\(b - Al*x);                      % backward Gauss-Seidel
        end

    end

    methods (Access = private)

        function setup(obj,A)
            obj.A = {A}; l = 1;
            while size(obj.A{l},1) > obj.nCoarse
                Al = obj.A{l};
                agg = obj.aggregate(Al);
                n = size(Al,1); nAgg = max(agg);
                P0 = sparse(1:n,agg,1,n,nAgg);
                P0 = P0*spdiags(1./sqrt(full(sum(P0,1)))',0,nAgg,nAgg);
                d  = full(diag(Al));
                DA = spdiags(1./d,0,n,n)*Al;
                rho = abs(eigs(DA,1,'largestabs','Tolerance',1e-2,'MaxIterations',50));
                obj.P{l} = P0 - (4/3/rho)*(DA*P0);              % smoothed prolongation
                obj.L{l} = tril(Al); obj.U{l} = triu(Al);
                Ac = obj.P{l}'*Al*obj.P{l}; obj.A{l+1} = (Ac+Ac')/2;
                l = l+1;
            end
            obj.nLevels = l;
            obj.coarseSolver = decomposition(obj.A{l},'chol');
        end

        function agg = aggregate(obj,A)
            % greedy aggregation on the strength graph |a_ij| >= theta sqrt(a_ii a_jj)
            n = size(A,1); d = sqrt(abs(full(diag(A))));
            [i,j,v] = find(A);
            keep = i ~= j & abs(v) >= obj.theta*d(i).*d(j);
            S = sparse(i(keep),j(keep),true,n,n);
            agg = zeros(n,1); nAgg = 0;
            for p = 1:n                                        % pass 1: whole free neighborhoods
                if agg(p), continue; end
                nb = find(S(:,p));
                if all(agg(nb) == 0)
                    nAgg = nAgg+1; agg([p; nb]) = nAgg;
                end
            end
            for p = find(agg == 0)'                            % pass 2: join a neighboring aggregate
                nb = find(S(:,p)); nb = nb(agg(nb) > 0);
                if isempty(nb), nAgg = nAgg+1; agg(p) = nAgg; else, agg(p) = agg(nb(1)); end
            end
        end

    end
end
