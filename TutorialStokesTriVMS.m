classdef TutorialStokesTriVMS < handle

    properties (Access = public)
        errors
    end

    properties (Access = private)
        mesh
        h
        nu
        cU
        cP
        uFun
        pFun
        freeU
        freeP
        fixedP
        tauU
        tauP
    end

    methods (Access = public)

        function obj = TutorialStokesTriVMS(s)
            if nargin == 0
                s = TutorialStokesTriVMS.createDefaultSettings();
            end
            obj.init(s);
            obj.createMesh(s.nNodes);
            obj.createSolutionFields();
            obj.createBoundaryConditions();
            obj.computeStabilizationParameters();
            [LHS, RHS] = obj.createSystem();
            x = LHS\RHS;
            obj.setSolution(x);
            obj.computeErrors();
        end

    end

    methods (Static, Access = private)

        function s = createDefaultSettings()
            s.nNodes = 17;
            s.cU     = NaN;
            s.cP     = 0;
        end

        function [L, w] = triangleQuadrature(n)
            k = 1:n-1;
            b = k./sqrt(4*k.^2 - 1);
            [V, E] = eig(diag(b,1) + diag(b,-1));
            [t, idx] = sort((diag(E) + 1)/2);
            wt = V(1,idx)'.^2;
            [U, Vt] = meshgrid(t, t);
            [WU, WV] = meshgrid(wt, wt);
            xi  = U(:);
            eta = Vt(:).*(1 - xi);
            w   = WU(:).*WV(:).*(1 - xi);
            L   = [1 - xi - eta, xi, eta];
        end

    end

    methods (Access = private)

        function init(obj, s)
            obj.nu = 1;
            obj.cU = s.cU;
            obj.cP = s.cP;
        end

        function createMesh(obj, n)
            obj.mesh = UnitTriangleMesh(n,n);
            obj.h    = 1/(n-1);
        end

        function createSolutionFields(obj)
            obj.uFun = LagrangianFunction.create(obj.mesh,2,'P1');
            obj.pFun = LagrangianFunction.create(obj.mesh,1,'P1');
        end

        function createBoundaryConditions(obj)
            X     = obj.mesh.coord;
            onB   = abs(X(:,1)) < 1e-12 | abs(X(:,1) - 1) < 1e-12 | ...
                    abs(X(:,2)) < 1e-12 | abs(X(:,2) - 1) < 1e-12;
            nodes = (1:size(X,1))';
            b     = nodes(onB);
            [~, obj.fixedP] = min(sum(X.^2,2));
            obj.freeU = setdiff(1:obj.uFun.nDofs, [2*b - 1; 2*b]);
            obj.freeP = setdiff(1:obj.pFun.nDofs, obj.fixedP);
        end

        function computeStabilizationParameters(obj)
            if isnan(obj.cU)
                obj.tauU = 1/obj.computeBubbleEigenvalue();
            else
                obj.tauU = obj.cU*obj.h^2/obj.nu;
            end
            obj.tauP = obj.cP*obj.nu;
        end

        function L = computeBubbleEigenvalue(obj)
            xe = obj.mesh.coord(obj.mesh.connec(1,:),:);
            T  = [ones(3,1), xe];
            C  = T\eye(3);
            dL = C(2:3,:);
            [l, wg] = obj.triangleQuadrature(5);
            K = 0;
            M = 0;
            for g = 1:numel(wg)
                b  = 27*prod(l(g,:));
                db = 27*dL*[l(g,2)*l(g,3); l(g,1)*l(g,3); l(g,1)*l(g,2)];
                K  = K + obj.nu*(db'*db)*wg(g);
                M  = M + b^2*wg(g);
            end
            L = K/M;
        end

        function [LHS, RHS] = createSystem(obj)
            Id = ConstantFunction.create(eye(2), obj.mesh);
            f  = AnalyticalFunction.create(@(x) obj.loadValue(x(1,:,:),x(2,:,:)), obj.mesh);
            K  = obj.integrateLHS(@(u,v) DDP(Grad(v),Grad(u)), obj.uFun, obj.uFun);
            B  = obj.integrateLHS(@(u,v) v.*DDP(SymGrad(u),Id), obj.pFun, obj.uFun);
            Du = obj.integrateLHS(@(u,v) DDP(SymGrad(v),Id).*DDP(SymGrad(u),Id), obj.uFun, obj.uFun);
            Lp = obj.integrateLHS(@(u,v) DP(Grad(v),Grad(u)), obj.pFun, obj.pFun);
            Fu = obj.integrateRHS(@(v) DP(f,v), obj.uFun);
            Fp = obj.integrateRHS(@(v) DP(f,Grad(v)), obj.pFun);

            A = [obj.nu*K + obj.tauP*Du, -B';
                 -B,                     -obj.tauU*Lp];
            b = [Fu; -obj.tauU*Fp];

            nU    = obj.uFun.nDofs;
            free  = [obj.freeU, nU + obj.freeP];
            fixed = nU + obj.fixedP;
            pFix  = obj.exactPressure(0, 0);
            LHS = A(free,free);
            RHS = b(free) - A(free,fixed)*pFix;
        end

        function K = integrateLHS(obj, f, test, trial)
            K = IntegrateLHS(f, test, trial, obj.mesh, 'Domain', 2);
        end

        function F = integrateRHS(obj, f, test)
            F = IntegrateRHS(f, test, obj.mesh, 'Domain', 4);
        end

        function setSolution(obj, x)
            nU = numel(obj.freeU);
            u = zeros(obj.uFun.nDofs,1);
            u(obj.freeU) = x(1:nU);
            p = zeros(obj.pFun.nDofs,1);
            p(obj.freeP)  = x(nU+1:end);
            p(obj.fixedP) = obj.exactPressure(0, 0);
            obj.uFun.setFValues(reshape(u,2,[])');
            obj.pFun.setFValues(p);
        end

        function computeErrors(obj)
            s   = obj.integrateErrorTerms();
            den = obj.nu*s(2) + obj.tauU*s(5);
            e.h        = obj.h;
            e.viscous  = sqrt(obj.nu*s(1)/den);
            e.gradDiv  = sqrt(obj.tauP*s(3)/den);
            e.pressure = sqrt(obj.tauU*s(4)/den);
            e.uError   = sqrt(s(6)/s(7));
            e.pError   = sqrt(s(8)/s(9));
            obj.errors = e;
        end

        function s = integrateErrorTerms(obj)
            X  = obj.mesh.coord;
            cn = obj.mesh.connec;
            u  = double(obj.uFun.fValues);
            p  = double(obj.pFun.fValues);
            [l, wg] = obj.triangleQuadrature(5);
            s = zeros(1,9);
            for e = 1:size(cn,1)
                nd = cn(e,:);
                xe = X(nd,:);
                T  = [ones(3,1), xe];
                C  = T\eye(3);
                dL = C(2:3,:);
                A2 = abs(det(T));
                Gh = u(nd,:)'*dL';
                gp = dL*p(nd);
                for g = 1:numel(wg)
                    lg = l(g,:);
                    xg = lg*xe;
                    [uE, GE, pE, gE] = obj.exactAt(xg(1), xg(2));
                    uh = u(nd,:)'*lg';
                    ph = lg*p(nd);
                    v = [sum(sum((GE - Gh).^2)), sum(GE(:).^2), trace(Gh)^2, ...
                         sum((gE - gp).^2), sum(gE.^2), ...
                         sum((uE - uh).^2), sum(uE.^2), (pE - ph)^2, pE^2];
                    s = s + A2*wg(g)*v;
                end
            end
        end

        function f = loadValue(obj, x, y)
            nu = obj.nu;
            fx = -24*nu*x.^4.*y + 12*nu*x.^4 + 48*nu*x.^3.*y - 24*nu*x.^3 - 48*nu*x.^2.*y.^3 ...
                 + 72*nu*x.^2.*y.^2 - 48*nu*x.^2.*y + 12*nu*x.^2 + 48*nu*x.*y.^3 - 72*nu*x.*y.^2 ...
                 + 24*nu*x.*y - 8*nu*y.^3 + 12*nu*y.^2 - 4*nu*y + 3*x.^2;
            fy = 48*nu*x.^3.*y.^2 - 48*nu*x.^3.*y + 8*nu*x.^3 - 72*nu*x.^2.*y.^2 + 72*nu*x.^2.*y ...
                 - 12*nu*x.^2 + 24*nu*x.*y.^4 - 48*nu*x.*y.^3 + 48*nu*x.*y.^2 - 24*nu*x.*y + 4*nu*x ...
                 - 12*nu*y.^4 + 24*nu*y.^3 - 12*nu*y.^2 + 3*y.^2;
            f = [fx; fy];
        end

        function p = exactPressure(~, x, y)
            p = x^3 + y^3 - 1/2;
        end

        function [u, G, p, gp] = exactAt(obj, x, y)
            X  = x*(1 - x);
            Y  = y*(1 - y);
            dX = 1 - 2*x;
            dY = 1 - 2*y;
            u  = [2*X^2*Y*dY; -2*X*dX*Y^2];
            G  = [4*X*dX*Y*dY, 2*X^2*(dY^2 - 2*Y);
                  -2*Y^2*(dX^2 - 2*X), -4*X*dX*Y*dY];
            p  = obj.exactPressure(x, y);
            gp = [3*x^2; 3*y^2];
        end

    end

end
