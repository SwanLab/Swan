classdef TutorialPlateKirchhoffTriSS < handle

    properties (Access = public)
        errors
    end

    properties (Access = private)
        mesh
        h
        nu
        D
        q0
        support
        model
        cTheta
        cQ
        cW
        thetaFun
        wFun
        shearFun
        freeTheta
        freeW
        tauTheta
        tauQ
        tauW
        gTheta
        gW
        phiConst
    end

    methods (Access = public)

        function obj = TutorialPlateKirchhoffTriSS(s)
            if nargin == 0
                s = TutorialPlateKirchhoffTriSS.createDefaultSettings();
            end
            obj.init(s);
            obj.createMesh(s.nNodes);
            obj.createMaterialProperties();
            obj.createSolutionFields();
            obj.createBoundaryConditions();
            obj.computeStabilizationParameters();
            [LHS, RHS] = obj.createSystem();
            x = LHS\RHS;
            obj.setSolution(x);
            obj.computeErrors(x, LHS, RHS);
        end

    end

    methods (Static, Access = private)

        function s = createDefaultSettings()
            s.nNodes  = 17;
            s.support = 'SS';
            s.model   = 'uncoupled';
            s.cTheta  = NaN;
            s.cQ      = 0;
            s.cW      = 1;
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
            obj.support = s.support;
            obj.model   = s.model;
            obj.cTheta  = s.cTheta;
            obj.cQ      = s.cQ;
            obj.cW      = s.cW;
        end

        function createMesh(obj, n)
            obj.mesh = UnitTriangleMesh(n,n);
            obj.h    = 1/(n-1);
        end

        function createMaterialProperties(obj)
            E = 1;
            t = 1;
            obj.nu = 0.3;
            obj.D  = E*t^3/(12*(1 - obj.nu^2));
            obj.q0 = 1;
        end

        function createSolutionFields(obj)
            obj.thetaFun = LagrangianFunction.create(obj.mesh,2,'P1');
            obj.wFun     = LagrangianFunction.create(obj.mesh,1,'P1');
            obj.shearFun = LagrangianFunction.create(obj.mesh,2,'P1');
        end

        function createBoundaryConditions(obj)
            X     = obj.mesh.coord;
            onX   = abs(X(:,1)) < 1e-12 | abs(X(:,1) - 1) < 1e-12;
            onY   = abs(X(:,2)) < 1e-12 | abs(X(:,2) - 1) < 1e-12;
            nodes = (1:size(X,1))';
            switch obj.support
                case 'SS'
                    fixedTheta = [2*nodes(onX); 2*nodes(onY) - 1];
                case 'clamped'
                    b = nodes(onX | onY);
                    fixedTheta = [2*b - 1; 2*b];
            end
            obj.freeTheta = setdiff(1:obj.thetaFun.nDofs, fixedTheta);
            obj.freeW     = setdiff(1:obj.wFun.nDofs, nodes(onX | onY));
        end

        function computeStabilizationParameters(obj)
            if isnan(obj.cTheta)
                obj.tauTheta = 1/obj.computeBubbleEigenvalue();
            else
                obj.tauTheta = obj.cTheta*obj.h^2/obj.D;
            end
            tQ = obj.cQ*obj.D/obj.h^2;
            obj.tauW = obj.cW*obj.h^4/obj.D;
            switch obj.model
                case 'uncoupled'
                    obj.tauQ   = tQ;
                    obj.gTheta = 0;
                    obj.gW     = 0;
                case 'coupled'
                    obj.tauQ   = tQ/(1 + obj.tauTheta*tQ);
                    obj.gTheta = obj.tauTheta;
                    obj.gW     = obj.tauW;
            end
        end

        function L = computeBubbleEigenvalue(obj)
            xe = obj.mesh.coord(obj.mesh.connec(1,:),:);
            T  = [ones(3,1), xe];
            C  = T\eye(3);
            dL = C(2:3,:);
            A2 = abs(det(T));
            [l, wg] = obj.triangleQuadrature(5);
            Kff = zeros(2);
            Mff = zeros(2);
            for g = 1:numel(wg)
                b  = 27*prod(l(g,:));
                db = 27*dL*[l(g,2)*l(g,3); l(g,1)*l(g,3); l(g,1)*l(g,2)];
                B  = [db(1) 0; 0 db(2); db(2)/sqrt(2) db(1)/sqrt(2)];
                Bd = db';
                dV = A2*wg(g);
                Kff = Kff + obj.D*((1 - obj.nu)*(B'*B) + obj.nu*(Bd'*Bd))*dV;
                Mff = Mff + b^2*eye(2)*dV;
            end
            L = max(eig(Kff, Mff));
        end

        function [LHS, RHS] = createSystem(obj)
            fT = obj.freeTheta;
            fW = obj.freeW;
            Kb = obj.createBendingMatrix();
            M  = obj.integrateLHS(@(u,v) DP(v,u), obj.thetaFun, obj.thetaFun);
            G  = obj.integrateLHS(@(u,v) DP(v,Grad(u)), obj.thetaFun, obj.wFun);
            Kw = obj.integrateLHS(@(u,v) DP(Grad(v),Grad(u)), obj.wFun, obj.wFun);
            Dv = obj.createDivergenceMatrix();
            [Fq, Fdiv, Fg, Fgw] = obj.createLoadVectors();

            t = obj.tauQ;
            k = obj.gTheta;
            a = 1 - t*k;
            Ktt = Kb(fT,fT) + t*M(fT,fT);
            Ktw = -t*G(fT,fW);
            Kww = t*Kw(fW,fW);
            KtQ = -a*M(fT,:);
            KwQ = a*G(:,fW)';
            KQQ = (t*k^2 - obj.tauTheta)*M - obj.tauW*Dv;
            LHS = [Ktt  Ktw  KtQ;
                   Ktw' Kww  KwQ;
                   KtQ' KwQ' KQQ];

            RHS = [zeros(numel(fT),1); Fq(fW); obj.tauW*Fdiv] ...
                + t*obj.gW*[Fg(fT); -Fgw(fW); k*Fg];

            [~, qq, gqq] = obj.loadIntegrals();
            obj.phiConst = t/2*obj.gW^2*gqq - obj.tauW/2*qq;
        end

        function K = createBendingMatrix(obj)
            D  = ConstantFunction.create(obj.D, obj.mesh);
            Id = ConstantFunction.create(eye(2), obj.mesh);
            nu = obj.nu;
            f  = @(u,v) D.*((1-nu).*DDP(SymGrad(v),SymGrad(u)) ...
                           + nu.*DDP(SymGrad(v),Id).*DDP(SymGrad(u),Id));
            K  = obj.integrateLHS(f, obj.thetaFun, obj.thetaFun);
        end

        function K = createDivergenceMatrix(obj)
            Id = ConstantFunction.create(eye(2), obj.mesh);
            f  = @(u,v) DDP(SymGrad(v),Id).*DDP(SymGrad(u),Id);
            K  = obj.integrateLHS(f, obj.shearFun, obj.shearFun);
        end

        function [Fq, Fdiv, Fg, Fgw] = createLoadVectors(obj)
            Id   = ConstantFunction.create(eye(2), obj.mesh);
            q    = AnalyticalFunction.create(@(x) obj.loadValue(x(1,:,:),x(2,:,:)), obj.mesh);
            gq   = AnalyticalFunction.create(@(x) obj.loadGradient(x(1,:,:),x(2,:,:)), obj.mesh);
            Fq   = obj.integrateRHS(@(v) q.*v, obj.wFun);
            Fdiv = obj.integrateRHS(@(v) q.*DDP(SymGrad(v),Id), obj.shearFun);
            Fg   = obj.integrateRHS(@(v) DP(gq,v), obj.thetaFun);
            Fgw  = obj.integrateRHS(@(v) DP(gq,Grad(v)), obj.wFun);
        end

        function K = integrateLHS(obj, f, test, trial)
            K = IntegrateLHS(f, test, trial, obj.mesh, 'Domain', 2);
        end

        function F = integrateRHS(obj, f, test)
            F = IntegrateRHS(f, test, obj.mesh, 'Domain', 4);
        end

        function setSolution(obj, x)
            nT = numel(obj.freeTheta);
            nW = numel(obj.freeW);
            theta = zeros(obj.thetaFun.nDofs,1);
            theta(obj.freeTheta) = x(1:nT);
            w = zeros(obj.wFun.nDofs,1);
            w(obj.freeW) = x(nT+1:nT+nW);
            Q = x(nT+nW+1:end);
            obj.thetaFun.setFValues(reshape(theta,2,[])');
            obj.wFun.setFValues(w);
            obj.shearFun.setFValues(reshape(Q,2,[])');
        end

        function computeErrors(obj, x, LHS, RHS)
            s    = obj.integrateErrorTerms();
            phiH = full(0.5*(x'*LHS*x) - RHS'*x) + obj.phiConst;
            qw   = obj.loadIntegrals();
            num  = obj.D*s(3) + obj.tauQ*s(10) + obj.tauTheta*s(11) + obj.tauW*s(12);
            den  = obj.D*s(4) + obj.tauTheta*s(6) + obj.tauW*s(13);
            e.h        = obj.h;
            e.idCheck  = full((x'*LHS*x - RHS'*x)/(RHS'*x));
            e.eC       = 2*(phiH + qw/2)/qw;
            e.ePhi     = sqrt(num/den);
            e.eTheta   = sqrt(s(3)/s(4));
            e.eThetaL2 = sqrt(s(7)/s(8));
            e.eKirch   = sqrt(s(9)/s(8));
            e.eQ       = sqrt(s(5)/s(6));
            e.eW       = sqrt(s(1)/s(2));
            obj.errors = e;
        end

        function s = integrateErrorTerms(obj)
            X  = obj.mesh.coord;
            cn = obj.mesh.connec;
            th = double(obj.thetaFun.fValues);
            w  = double(obj.wFun.fValues);
            Q  = double(obj.shearFun.fValues);
            [l, wg] = obj.triangleQuadrature(5);
            s = zeros(1,13);
            for e = 1:size(cn,1)
                nd = cn(e,:);
                xe = X(nd,:);
                T  = [ones(3,1), xe];
                C  = T\eye(3);
                dL = C(2:3,:);
                A2 = abs(det(T));
                Gh = th(nd,:)'*dL';
                gw = dL*w(nd);
                divQh = trace(Q(nd,:)'*dL');
                for g = 1:numel(wg)
                    lg = l(g,:);
                    xg = lg*xe;
                    [wE, thE, gE, QE] = obj.exactAt(xg(1), xg(2));
                    qE   = obj.loadValue(xg(1), xg(2));
                    wh   = lg*w(nd);
                    thh  = th(nd,:)'*lg';
                    Qh   = Q(nd,:)'*lg';
                    gh   = thh - gw + obj.gTheta*Qh - obj.gW*obj.loadGradient(xg(1), xg(2));
                    Qtot = Qh - obj.tauQ*gh;
                    v = [(wE - wh)^2, wE^2, ...
                         obj.bendingDensity(gE - Gh), obj.bendingDensity(gE), ...
                         sum((QE - Qtot).^2), sum(QE.^2), ...
                         sum((thE - thh).^2), sum(thE.^2), sum((gw - thh).^2), ...
                         sum(gh.^2), sum((QE - Qh).^2), (qE + divQh)^2, qE^2];
                    s = s + A2*wg(g)*v;
                end
            end
        end

        function a = bendingDensity(obj, G)
            e = 0.5*(G + G');
            a = (1 - obj.nu)*sum(e(:).^2) + obj.nu*trace(e)^2;
        end

        function q = loadValue(obj, x, y)
            sx = sin(pi*x);
            sy = sin(pi*y);
            switch obj.support
                case 'SS'
                    q = obj.q0*sx.*sy;
                case 'clamped'
                    q = obj.q0*(8*sx.^2.*sy.^2 - 3*sx.^2 - 3*sy.^2 + 1);
            end
        end

        function g = loadGradient(obj, x, y)
            switch obj.support
                case 'SS'
                    g = obj.q0*pi*[cos(pi*x).*sin(pi*y); sin(pi*x).*cos(pi*y)];
                case 'clamped'
                    g = obj.q0*pi*[sin(2*pi*x).*(8*sin(pi*y).^2 - 3);
                                   sin(2*pi*y).*(8*sin(pi*x).^2 - 3)];
            end
        end

        function [qw, qq, gqq] = loadIntegrals(obj)
            q0 = obj.q0;
            switch obj.support
                case 'SS'
                    qw  = q0^2/(16*pi^4*obj.D);
                    qq  = q0^2/4;
                    gqq = q0^2*pi^2/2;
                case 'clamped'
                    qw  = q0^2/(32*pi^4*obj.D);
                    qq  = 5*q0^2/4;
                    gqq = 9*pi^2*q0^2;
            end
        end

        function [w, th, gth, Q] = exactAt(obj, x, y)
            q0 = obj.q0;
            sx = sin(pi*x);
            sy = sin(pi*y);
            switch obj.support
                case 'SS'
                    W   = q0/(4*pi^4*obj.D);
                    cx  = cos(pi*x);
                    cy  = cos(pi*y);
                    w   = W*sx*sy;
                    th  = W*pi*[cx*sy; sx*cy];
                    gth = W*pi^2*[-sx*sy, cx*cy; cx*cy, -sx*sy];
                    Q   = q0/(2*pi)*[cx*sy; sx*cy];
                case 'clamped'
                    W   = q0/(8*pi^4*obj.D);
                    s2x = sin(2*pi*x);
                    s2y = sin(2*pi*y);
                    w   = W*sx^2*sy^2;
                    th  = W*pi*[s2x*sy^2; s2y*sx^2];
                    gth = W*pi^2*[2*cos(2*pi*x)*sy^2, s2x*s2y; s2x*s2y, 2*cos(2*pi*y)*sx^2];
                    Q   = -q0/(4*pi)*[(2*cos(2*pi*y) - 1)*s2x; (2*cos(2*pi*x) - 1)*s2y];
            end
        end

    end

end
