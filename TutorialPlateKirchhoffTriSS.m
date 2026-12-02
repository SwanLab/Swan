classdef TutorialPlateKirchhoffTriSS < handle
    % Kirchhoff plate on TRIANGLES, mixed form with Lagrange multiplier,
    % simply supported square plate under bi-sinusoidal load (Navier solution).
    % Same structure as TutorialPlateKirchhoffTriVMS, following Alex's notes
    % (Section 5, extended to the plate).
    %
    %   L = D/2 a(theta,theta) - (q,w) + (tau, grad w - theta)
    %   a(theta,dtheta) = (1-nu) (eps(theta), eps(dtheta)) + nu (div theta, div dtheta)
    %
    %   D a(theta, dtheta) - (tau, dtheta)  = 0
    %                        (tau, grad dw) = (q, dw)
    %  -(theta, dtau) + (grad w, dtau)      = 0          (theta = grad w)
    %
    %   theta, w : P1 (triangles)     tau (shear force, multiplier) : P1 (default) or P0
    %   TutorialPlateKirchhoffTriSS(n, verbose, shearSpace), shearSpace = 'P1' | 'P0'
    %   UnitTriangleMesh(n,n): h = 1/(n-1) = longest edge of each triangle
    %
    % Simply supported (hard): w = 0 on the boundary and tangential rotation = 0
    %   x = 0,1 : theta_y = 0        y = 0,1 : theta_x = 0
    % (the normal rotation is free: M_nn = 0 is the natural condition).
    % The Poisson term nu (div theta, div dtheta) is needed here: with a clamped
    % plate it integrates to zero, with a simply supported plate it does not.
    %
    % Load and exact solution (a = 1, m = 0):
    %   q     = q0 sin(pi x) sin(pi y)
    %   w     = q0/(4 pi^4 D) sin(pi x) sin(pi y)
    %   theta = grad w
    %   tau   = -D grad(Lap w) = q0/(2 pi) [cos(pi x) sin(pi y); sin(pi x) cos(pi y)]
    %
    % Residual of the moment equilibrium: R = m + div(D eps(theta)) + tau.
    % With m = 0 and P1 rotations, R = tau in each triangle, so Alex's term
    %   -tauStab/2 sum_K ||tau||_K^2   ->   -tauStab (tau, dtau)_K  in the tau-tau block.
    %
    % Cases (solveCase(type, c)):
    %   'galerkin' : no stabilization (zero tau-tau block), pinv if singular
    %   'residual' : Alex's term with tauStab = c h^s / D, s = obj.tauExponent (default 2).
    %                s = 2 locks (error ~ 1/c, does not converge); s = 1 converges O(h) in E.
    %                c = [] -> c from the bubble: tauStab = 1/L,
    %                L = max eig(K_ff, M_ff) for the cubic bubble b = 27 l1 l2 l3
    %   'bubble'   : exact condensation of the same bubble (static condensation)
    %   'uncoupled': subscales in theta (eta, bubbles) and in the shear (zeta, elementwise),
    %                uncoupled model H0 = diag(1/tauTheta I, -1/tauQ I), c = [cTheta cQ]:
    %                  phi0 = L - sum_K tauTheta/2 ||R_theta||^2 + sum_K tauQ/2 ||theta - grad w||^2
    %                tauTheta = cTheta h^s/D (cTheta = NaN -> 1/L of the bubble), tauQ = cQ D/h^2
    %                c = [cTheta cQ cW] adds the deflection subscale, tauW = cW h^4/D:
    %                  - tauW/2 ||q + div Q||^2   (for P0 shear div Q = 0 and it is a constant)
    %   'coupled'  : subscales (omega, eta, zeta), coupled model, c = [cTheta cQ cW], tauW = cW h^4/D:
    %                  phi = L - tauW/2 ||q + div Q||^2 - sum_K tauTheta/2 ||Q||^2
    %                        + tauHat/2 ||theta + tauTheta Q - grad w - tauW grad q||^2
    %                (P1 shear: div Q_h is constant in K, so grad R_w = grad q)
    %                tauHat = tauQ/(1 + tauTheta tauQ) (zeta elementwise linear: grad div zeta = 0, S scalar)
    %
    % Errors (relative, w.r.t. the exact solution):
    %   eW     = ||w - w_h|| / ||w||                                  (L2)
    %   eTheta   = sqrt(a(theta - theta_h)) / sqrt(a(theta))         (energy, H1-type, O(h) at best)
    %   eThetaL2 = ||theta - theta_h|| / ||theta||                    (L2, O(h^2) at best)
    %   eKirch   = ||grad w_h - theta_h|| / ||theta||                 (Kirchhoff constraint defect)
    %   eTau   = ||tau - tau_h|| / ||tau||                            (L2; tau_h = Q_h + tauQ (grad w_h - theta_h), total shear)
    %   ePhi   = |||e|||_phi / |||u|||_phi, norm of the quadratic terms of phi (concave ones with - sign):
    %            |||(th,w,Q)|||^2 = D a(th,th) + tauQ ||g||^2 + sum_K tauTheta ||Q||_K^2 + tauW ||div Q||^2
    %   eC     = 2 (phi_h(x_h) - L(u)) / (q,w)                       (value of phi at the discrete saddle point)
    %   eWc    = |w_h(0.5,0.5) - w(0.5,0.5)| / w(0.5,0.5)
    % (To avoid confusion: tau is the shear force, tauStab the parameter.)

    properties (Access = public)
        results
        tauExponent = 2                          % tauStab = c h^s / D, s = tauExponent
        tauQ        = 0                          % coefficient of 1/2||g||^2: tauQ (uncoupled), tauHat (coupled)
        gTheta      = 0                          % g = theta - grad w + gTheta Q - tauW grad q (gTheta = tauTheta if coupled)
        tauW        = 0                          % deflection subscale parameter
        gW          = 0                          % coefficient of grad q in g (= tauW if coupled)
    end

    properties (Access = private)
        mesh
        h
        nu
        D
        q0
        thetaFun
        wFun
        tauFun
        bcT,bcW,bcTau
        tauStab
        verbose
        galerkinBlocks      % Ktheta, Mthetatau, Nwtau, RHS: assembled once, reused by every case
        shearSpace          % 'P1' or 'P0'
        phiConst            % constant term of phi (subscale terms in q only)
    end

    methods (Access = public)

        function obj = TutorialPlateKirchhoffTriSS(n, verbose, shearSpace)
            if nargin < 1, n = 17; end
            if nargin < 2, verbose = true; end
            if nargin < 3, shearSpace = 'P1'; end
            obj.verbose = verbose;
            obj.shearSpace = shearSpace;
            obj.createMesh(n)
            obj.createMaterialProperties()
            obj.createSolutionField()
            obj.createBoundaryConditions()
        end

        function res = solveCase(obj, type, c)
            if nargin < 3, c = []; end
            [LHS, RHS] = obj.createLHS(type, c);

            res = struct('type', type, 'h', obj.h, 'cInput', NaN, 'c', NaN, ...
                         'nullDim', NaN, 'rcond', NaN, 'eTheta', NaN, ...
                         'eThetaL2', NaN, 'eKirch', NaN, 'ePhi', NaN, 'eC', NaN, 'idCheck', NaN, 'cQ', NaN, 'cW', NaN, ...
                         'eTau', NaN, 'eW', NaN, 'eWc', NaN);
            if strcmp(type, 'residual')
                if isempty(c), res.cInput = -1; else, res.cInput = c; end
            end
            if any(strcmp(type, {'uncoupled','coupled'}))
                res.cInput = c(1); res.cQ = c(2);
            end
            if numel(c) > 2, res.cW = c(3); end
            if strcmp(type, 'galerkin')
                if size(LHS,1) > 6000
                    % too big for null/pinv: Galerkin is singular, skip
                    obj.printLine(res);
                    return
                end
                res.rcond   = rcond(full(LHS));
                Nker        = null(full(LHS));
                res.nullDim = size(Nker,2);
                if res.nullDim > 0
                    x = pinv(full(LHS))*RHS;          % minimum-norm solution
                else
                    x = LHS\RHS;
                end
            else
                x = LHS\RHS;
            end
            obj.setSolution(x);
            res.idCheck = full((x'*LHS*x - RHS'*x)/(RHS'*x));      % stationarity: x'Kx = b'x
            phiH  = full(0.5*(x'*LHS*x) - RHS'*x) + obj.phiConst;    % phi at the discrete saddle point
            qw    = obj.q0^2/(16*pi^4*obj.D);                        % (q, w) of the exact solution
            res.eC = 2*(phiH - (-qw/2))/qw;                          % L(u) = -(q,w)/2

            D = obj.D;
            res.c = obj.tauStab(1)*D/obj.h^2;          % c actually used (uniform mesh)
            res = obj.computeErrors(res);
            obj.printLine(res);
            obj.results = res;
        end

        function plotResults(obj, type)
            X   = obj.mesh.coord;
            cn  = obj.mesh.connec;
            w   = double(obj.wFun.fValues);
            tau = double(obj.tauFun.fValues);            % nElem x 2 (P0)
            [~, ~, tauEx] = obj.exactAtCentroids();

            figure('Name', ['Kirchhoff SS tria - ' type], 'Position', [100 100 1300 650])
            subplot(2,3,1)
            patch('Faces', cn, 'Vertices', X, 'FaceVertexCData', w, ...
                  'FaceColor', 'interp', 'EdgeColor', [0.7 0.7 0.7]);
            axis equal tight; colorbar; title(['w_h - ' type])
            subplot(2,3,2)
            patch('Faces', cn, 'Vertices', X, 'FaceVertexCData', tau(:,1), ...
                  'FaceColor', 'flat', 'EdgeColor', [0.7 0.7 0.7]);
            axis equal tight; colorbar; title(['\tau_{x,h} - ' type])
            subplot(2,3,3)
            patch('Faces', cn, 'Vertices', X, 'FaceVertexCData', tau(:,2), ...
                  'FaceColor', 'flat', 'EdgeColor', [0.7 0.7 0.7]);
            axis equal tight; colorbar; title(['\tau_{y,h} - ' type])
            subplot(2,3,4)
            patch('Faces', cn, 'Vertices', X, 'FaceVertexCData', obj.exactW(X), ...
                  'FaceColor', 'interp', 'EdgeColor', 'none');
            axis equal tight; colorbar; title('w exact')
            subplot(2,3,5)
            patch('Faces', cn, 'Vertices', X, 'FaceVertexCData', tauEx(:,1), ...
                  'FaceColor', 'flat', 'EdgeColor', 'none');
            axis equal tight; colorbar; title('\tau_x exact')
            subplot(2,3,6)
            patch('Faces', cn, 'Vertices', X, 'FaceVertexCData', tauEx(:,2), ...
                  'FaceColor', 'flat', 'EdgeColor', 'none');
            axis equal tight; colorbar; title('\tau_y exact')
        end

    end

    methods (Static, Access = public)

        function T = convergenceStudy(nList, cList, doPlot)
            % Runs galerkin, residual (bubble c and every c in cList) and bubble
            % on every mesh in nList. Returns a table-like struct array and
            % plots E vs h (one curve per case) and E vs c (fixed h).
            if nargin < 3, doPlot = true; end
            T = [];
            for n = nList
                obj = TutorialPlateKirchhoffTriSS(n, false);
                fprintf('\n=== n = %d nodes per side, h = %.4f ===\n', n, 1/(n-1));
                T = [T, obj.solveCase('galerkin')];
                T = [T, obj.solveCase('residual', [])];
                T = [T, obj.solveCase('bubble')];
                for c = cList
                    r = obj.solveCase('residual', c);
                    T = [T, r];
                end
            end
            TutorialPlateKirchhoffTriSS.printSlopes(T, cList);
            if doPlot
                TutorialPlateKirchhoffTriSS.plotConvergence(T, cList);
            end
        end

        function printSlopes(T, cList)
            fprintf('\nConvergence rates between the two finest meshes (E, eTheta, eTau, eW):\n');
            labels = [{'galerkin', 'residual (bubble c)', 'bubble'}, ...
                      arrayfun(@(c) sprintf('residual c = %g', c), cList, 'UniformOutput', false)];
            for k = 1:numel(labels)
                Tk = TutorialPlateKirchhoffTriSS.selectCase(T, k, cList);
                Tk = Tk(~isnan([Tk.ePhi]));
                if numel(Tk) < 2, fprintf('  %-22s  (not enough meshes)\n', labels{k}); continue; end
                a = Tk(end-1); b = Tk(end);
                s = @(f) log(a.(f)/b.(f))/log(a.h/b.h);
                fprintf('  %-22s  %5.2f  %5.2f  %5.2f  %5.2f\n', labels{k}, ...
                        s('ePhi'), s('eTheta'), s('eTau'), s('eW'));
            end
        end

        function plotConvergence(T, cList)
            labels = [{'Galerkin', 'Residual, c bubble', 'Bubble (exact cond.)'}, ...
                      arrayfun(@(c) sprintf('Residual, c = %g', c), cList, 'UniformOutput', false)];
            styles = {'ks-', 'bo-', 'r^-'};
            figure('Name', 'Kirchhoff SS - convergence', 'Position', [100 100 1300 450])
            fields = {'ePhi', 'eTau', 'eW'};
            names  = {'E (mesh norm)', '||\tau - \tau_h|| / ||\tau||', '||w - w_h|| / ||w||'};
            for p = 1:3
                subplot(1,3,p)
                for k = 1:numel(labels)
                    Tk = TutorialPlateKirchhoffTriSS.selectCase(T, k, cList);
                    v  = [Tk.(fields{p})];
                    if all(isnan(v)), continue; end
                    if k <= 3, st = styles{k}; else, st = '.--'; end
                    loglog([Tk.h], v, st, 'DisplayName', labels{k}); hold on
                end
                hs = unique([T.h]);
                loglog(hs, 0.5*hs/max(hs), 'k:', 'DisplayName', 'slope 1');
                loglog(hs, 0.5*(hs/max(hs)).^2, 'k-.', 'DisplayName', 'slope 2');
                grid on; xlabel('h'); title(names{p});
                if p == 1, legend('Location', 'best'); end
            end

            % E vs c on the finest mesh (the vertical line h = const of the sketch)
            hs = unique([T.h]);
            hF = min(hs);
            TF = T(abs([T.h] - hF) < 1e-12 & strcmp({T.type}, 'residual'));
            [cs, idx] = sort([TF.c]);
            figure('Name', 'Kirchhoff SS - E vs c', 'Position', [100 600 600 450])
            loglog(cs, [TF(idx).ePhi], 'o-'); hold on; grid on
            TB = T(abs([T.h] - hF) < 1e-12 & strcmp({T.type}, 'bubble'));
            if ~isempty(TB)
                loglog(TB.c, TB.ePhi, 'r^', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
                legend('Residual (Alex)', 'Bubble (equivalent c)', 'Location', 'best');
            end
            xlabel('c  (\tau_{stab} = c h^2 / D)'); ylabel('e_\phi');
            title(sprintf('E vs c, h = %.4f', hF));
        end

        function Tk = selectCase(T, k, cList)
            isRes = strcmp({T.type}, 'residual');
            switch k
                case 1, Tk = T(strcmp({T.type}, 'galerkin'));
                case 2, Tk = T(isRes & [T.cInput] < 0);
                case 3, Tk = T(strcmp({T.type}, 'bubble'));
                otherwise
                    Tk = T(isRes & abs([T.cInput] - cList(k-3)) < 1e-14);
            end
        end

    end

    methods (Access = private)

        function createMesh(obj, n)
            obj.mesh = UnitTriangleMesh(n,n);       % n x n nodes + cell centres
            obj.h    = 1/(n-1);                     % longest edge of each triangle
        end

        function createSolutionField(obj)
           obj.thetaFun = LagrangianFunction.create(obj.mesh,2,'P1');
           obj.wFun     = LagrangianFunction.create(obj.mesh,1,'P1');
           obj.tauFun   = LagrangianFunction.create(obj.mesh,2,obj.shearSpace);
        end

        function createMaterialProperties(obj)
          E  = 1;  t = 1;
          obj.nu = 0.3;
          obj.D  = E*t^3/(12*(1 - obj.nu^2));
          obj.q0 = 1;
        end

        % ------------------------------------------------------------------
        %  LHS: Galerkin blocks + tau-tau block
        % ------------------------------------------------------------------

        function [LHS, RHS] = createLHS(obj, type, c)
            if isempty(obj.galerkinBlocks)
                obj.galerkinBlocks = obj.createGalerkinBlocks();
            end
            Ktheta    = obj.galerkinBlocks.Ktheta;
            Mthetatau = obj.galerkinBlocks.Mthetatau;
            Nwtau     = obj.galerkinBlocks.Nwtau;

            switch type
                case 'galerkin'
                    Ktautau = sparse(obj.tauFun.nDofs, obj.tauFun.nDofs);
                    obj.tauStab = zeros(size(obj.mesh.connec,1),1);
                case {'uncoupled','coupled'}
                    cTheta = c(1); if isnan(cTheta), cTheta = []; end
                    Ktautau = obj.createResidualTerm(cTheta);
                case 'residual'
                    Ktautau = obj.createResidualTerm(c);
                case 'bubble'
                    Ktautau = obj.createBubbleCondensation();
            end
            Ktautau = obj.reduceMatrix(Ktautau,obj.bcTau,obj.bcTau);

            nTheta = length(obj.computeFreeDofs(obj.bcT));
            nW     = length(obj.computeFreeDofs(obj.bcW));
            Zthetaw = sparse(nTheta,nW);
            Zww     = sparse(nW,nW);
            RHS = obj.galerkinBlocks.RHS;
            obj.tauQ = 0; obj.gTheta = 0; obj.tauW = 0; obj.gW = 0; obj.phiConst = 0;
            MthetaQ = -Mthetatau;  NwQ = Nwtau;
            if any(strcmp(type, {'uncoupled','coupled'}))
                if numel(c) > 2, obj.tauW = c(3)*obj.h^4/obj.D; end
                % + tauQ/2 ||g||^2, g = theta - grad w + gTheta Q - fW, fW = gW grad q
                tauQ = c(2)*obj.D/obj.h^2;
                obj.tauQ = tauQ;
                if strcmp(type, 'coupled')
                    tauTh = obj.tauStab(1);
                    obj.tauQ   = tauQ/(1 + tauTh*tauQ);
                    obj.gTheta = tauTh;
                    obj.gW     = obj.tauW;
                end
                t = obj.tauQ; k = obj.gTheta;
                [Mtt, Gtw, Kww, MQQ] = obj.createShearPenaltyBlocks();
                Ktheta  = Ktheta + t*Mtt;
                Zthetaw = -t*Gtw;
                Zww     = t*Kww;
                MthetaQ = MthetaQ + t*k*Mthetatau;
                NwQ     = NwQ - t*k*Nwtau;
                Ktautau = Ktautau + t*k^2*MQQ;
                if obj.gW > 0
                    RHS = RHS + t*obj.createSubscaleLoad(k);
                    obj.phiConst = obj.phiConst + t/2*obj.gW^2*obj.q0^2*pi^2/2;   % t/2 ||gW grad q||^2
                end
                if obj.tauW > 0
                    % - tauW/2 ||q + div Q||^2
                    [DQQ, FQ] = obj.createDivergenceBlocks();
                    Ktautau = Ktautau - obj.tauW*DQQ;
                    nTh = length(obj.computeFreeDofs(obj.bcT)); nWf = length(obj.computeFreeDofs(obj.bcW));
                    RHS = RHS + [zeros(nTh+nWf,1); obj.tauW*FQ];
                    obj.phiConst = obj.phiConst - obj.tauW/2*obj.q0^2/4;            % -tauW/2 ||q||^2
                end
            end

            LHS = [Ktheta       Zthetaw   MthetaQ;
                   Zthetaw'     Zww       NwQ;
                   MthetaQ'     NwQ'      Ktautau];
        end

        function F = createSubscaleLoad(obj, k)
            % A' fW for the term 1/2||A x - fW||^2, A x = theta - grad w + k Q, fW = tauW grad q
            q0 = obj.q0; tw = obj.gW;
            fW = AnalyticalFunction.create(@(x) tw*q0*pi*[cos(pi*x(1,:,:)).*sin(pi*x(2,:,:)); ...
                                                         sin(pi*x(1,:,:)).*cos(pi*x(2,:,:))], obj.mesh);
            Ft = IntegrateRHS(@(v) DP(fW,v), obj.thetaFun, obj.mesh, 'Domain', 4);
            Fw = IntegrateRHS(@(v) DP(fW,Grad(v)), obj.wFun, obj.mesh, 'Domain', 4);
            FQ = IntegrateRHS(@(v) DP(fW,v), obj.tauFun, obj.mesh, 'Domain', 4);
            F  = [obj.reduceVector(Ft,obj.bcT); -obj.reduceVector(Fw,obj.bcW); k*obj.reduceVector(FQ,obj.bcTau)];
        end

        function [DQQ, FQ] = createDivergenceBlocks(obj)
            % (div Q, div dQ) and (q, div dQ); div written as eps:I
            Id = ConstantFunction.create(eye(2), obj.mesh);
            f   = @(u,v) DDP(SymGrad(v),Id).*DDP(SymGrad(u),Id);
            DQQ = IntegrateLHS(f,obj.tauFun,obj.tauFun,obj.mesh,'Domain',2);
            DQQ = obj.reduceMatrix(DQQ,obj.bcTau,obj.bcTau);
            q0 = obj.q0;
            q  = AnalyticalFunction.create(@(x) q0*sin(pi*x(1,:,:)).*sin(pi*x(2,:,:)), obj.mesh);
            FQ = IntegrateRHS(@(v) q.*DDP(SymGrad(v),Id), obj.tauFun, obj.mesh, 'Domain', 4);
            FQ = obj.reduceVector(FQ,obj.bcTau);
        end

        function [Mtt, Gtw, Kww, MQQ] = createShearPenaltyBlocks(obj)
            % (theta, dtheta), (grad w, dtheta), (grad w, grad dw), (Q, dQ)
            f   = @(u,v) DP(v,u);
            Mtt = IntegrateLHS(f,obj.thetaFun,obj.thetaFun,obj.mesh,'Domain',2);
            Mtt = obj.reduceMatrix(Mtt,obj.bcT,obj.bcT);
            f   = @(u,v) DP(v,Grad(u));
            Gtw = IntegrateLHS(f,obj.thetaFun,obj.wFun,obj.mesh,'Domain',2);
            Gtw = obj.reduceMatrix(Gtw,obj.bcT,obj.bcW);
            f   = @(u,v) DP(Grad(v),Grad(u));
            Kww = IntegrateLHS(f,obj.wFun,obj.wFun,obj.mesh,'Domain',2);
            Kww = obj.reduceMatrix(Kww,obj.bcW,obj.bcW);
            f   = @(u,v) DP(v,u);
            MQQ = IntegrateLHS(f,obj.tauFun,obj.tauFun,obj.mesh,'Domain',2);
            MQQ = obj.reduceMatrix(MQQ,obj.bcTau,obj.bcTau);
        end

        function G = createGalerkinBlocks(obj)
            D  = ConstantFunction.create(obj.D, obj.mesh);
            nu = obj.nu;
            Id = ConstantFunction.create(eye(2), obj.mesh);
            % D [ (1-nu) eps(theta):eps(dtheta) + nu div(theta) div(dtheta) ]
            % (div is written as eps:I, Divergence() is not defined on test functions)
            f = @(u,v) D.*((1-nu).*DDP(SymGrad(v),SymGrad(u)) ...
                           + nu.*DDP(SymGrad(v),Id).*DDP(SymGrad(u),Id));
            Ktheta = IntegrateLHS(f,obj.thetaFun,obj.thetaFun,obj.mesh,'Domain',2);
            Ktheta = obj.reduceMatrix(Ktheta,obj.bcT,obj.bcT);

            f = @(u,v) DP(v,u);
            Mthetatau = IntegrateLHS(f,obj.thetaFun,obj.tauFun,obj.mesh,'Domain',2);
            Mthetatau = obj.reduceMatrix(Mthetatau,obj.bcT,obj.bcTau);

            f = @(u,v) DP(u,Grad(v));
            Nwtau = IntegrateLHS(f,obj.wFun,obj.tauFun,obj.mesh,'Domain',2);
            Nwtau = obj.reduceMatrix(Nwtau,obj.bcW,obj.bcTau);

            G.Ktheta = Ktheta; G.Mthetatau = Mthetatau; G.Nwtau = Nwtau;
            G.RHS    = obj.createRHS();
        end

        function RHS = createRHS(obj)
            q0 = obj.q0;
            q  = AnalyticalFunction.create(@(x) q0*sin(pi*x(1,:,:)).*sin(pi*x(2,:,:)), obj.mesh);

            nTheta   = length(obj.computeFreeDofs(obj.bcT));
            RHStheta = zeros(nTheta,1);                   % m = 0

            fw = @(v) q.*v;
            RHSw = IntegrateRHS(fw,obj.wFun,obj.mesh,'Domain',4);
            RHSw = obj.reduceVector(RHSw,obj.bcW);

            % m = 0: the stabilizing term -tauStab/2 ||m + tau||^2 gives no RHS
            nTau   = length(obj.computeFreeDofs(obj.bcTau));
            RHStau = zeros(nTau,1);

            RHS = [RHStheta;RHSw;RHStau];
        end

        function setSolution(obj, x)
            nTheta = length(obj.computeFreeDofs(obj.bcT));
            nW     = length(obj.computeFreeDofs(obj.bcW));
            nTau   = length(obj.computeFreeDofs(obj.bcTau));

            tF   = x(1:nTheta,1);
            wF   = x((nTheta+1):(nTheta+nW),1);
            tauF = x((nTheta+nW+1):(nTheta+nW+nTau),1);

            thetaT = zeros(obj.thetaFun.nDofs,1);
            thetaT(obj.computeFreeDofs(obj.bcT),1) = tF;
            thetaT = reshape(thetaT,obj.thetaFun.ndimf,[])';
            obj.thetaFun.setFValues(thetaT);

            wT = zeros(obj.wFun.nDofs,1);
            wT(obj.computeFreeDofs(obj.bcW),1) = wF;
            obj.wFun.setFValues(wT);

            tauT = zeros(obj.tauFun.nDofs,1);
            tauT(obj.computeFreeDofs(obj.bcTau),1) = tauF;
            tauT = reshape(tauT,obj.tauFun.ndimf,[])';
            obj.tauFun.setFValues(tauT);
        end

        % ------------------------------------------------------------------
        %  Stabilization of the tau-tau block
        % ------------------------------------------------------------------

        function [Kff, Mff, Mft, A2] = bubbleBlocks(obj, e)
            % Fine rotations eta = c_x b e_x + c_y b e_y, b = 27 l1 l2 l3
            D  = obj.D; nu = obj.nu;
            xe = obj.mesh.coord(obj.mesh.connec(e,:),:);
            T  = [ones(3,1), xe];
            C  = T \ eye(3);
            dL = C(2:3,:);                               % grad of l_i (2 x 3)
            A2 = abs(det(T));                            % 2 * area
            [L, w] = obj.triangleQuadrature(5);
            Kff = zeros(2); Mff = zeros(2); Mft = zeros(2);
            for g = 1:numel(w)
                l  = L(g,:);
                b  = 27*l(1)*l(2)*l(3);
                db = 27*(dL(:,1)*l(2)*l(3) + dL(:,2)*l(1)*l(3) + dL(:,3)*l(1)*l(2));
                B  = [db(1) 0; 0 db(2); db(2)/sqrt(2) db(1)/sqrt(2)];   % eps:eps = B'B
                Bd = [db(1) db(2)];                                     % div eta
                wd = A2*w(g);
                Kff = Kff + D*((1-nu)*(B'*B) + nu*(Bd'*Bd))*wd;
                Mff = Mff + b^2*eye(2)*wd;
                Mft = Mft + b*eye(2)*wd;                 % (tau, eta), tau constant
            end
        end

        function Ktautau = createResidualTerm(obj, c)
            % -tauStab (tau, dtau), tauStab = c h^s/D (c = [] -> 1/L of the bubble); uniform mesh
            nElem  = size(obj.mesh.connec,1);
            obj.tauStab = zeros(nElem,1);
            for e = 1:nElem
                [Kff, Mff] = obj.bubbleBlocks(e);
                if isempty(c)
                    obj.tauStab(e) = 1/max(eig(Kff, Mff));
                else
                    obj.tauStab(e) = c*obj.h^obj.tauExponent/obj.D;
                end
            end
            tauTh = obj.tauStab(1);
            assert(max(obj.tauStab) - min(obj.tauStab) < 1e-12*tauTh, 'uniform mesh assumed');
            MQQ = IntegrateLHS(@(u,v) DP(v,u),obj.tauFun,obj.tauFun,obj.mesh,'Domain',2);
            Ktautau = -tauTh*MQQ;
        end

        function Ktautau = createBubbleCondensation(obj)
            assert(strcmp(obj.shearSpace,'P0'), 'bubble condensation implemented for P0 shear only');
            % -Mft' Kff^-1 Mft per element (exact condensation of the bubble).
            % eps(N) is constant and b = 0 on dK, so only the tau-tau block changes.
            nElem  = size(obj.mesh.connec,1);
            dofTau = obj.tauFun.getDofConnec();
            n  = obj.tauFun.nDofs;
            I  = zeros(4*nElem,1); J = I; V = I;
            obj.tauStab = zeros(nElem,1);
            for e = 1:nElem
                [Kff, ~, Mft, A2] = obj.bubbleBlocks(e);
                Se = -Mft'*(Kff\Mft);
                [jj, ii] = meshgrid(dofTau(e,:), dofTau(e,:));
                k = 4*(e-1) + (1:4);
                I(k) = ii(:); J(k) = jj(:); V(k) = Se(:);
                obj.tauStab(e) = -trace(Se)/2/(A2/2);        % equivalent tauStab
            end
            Ktautau = sparse(I, J, V, n, n);
        end

        function [L, w] = triangleQuadrature(obj, n)
            % Collapsed Gauss rule on the reference triangle, weights sum to 1/2
            k  = 1:n-1;
            be = k./sqrt(4*k.^2 - 1);
            [Vg, Dg] = eig(diag(be,1) + diag(be,-1));
            [t, idx] = sort((diag(Dg) + 1)/2);
            wt = Vg(1,idx)'.^2;
            [U, Vv] = meshgrid(t, t);
            [WU, WV] = meshgrid(wt, wt);
            xi  = U(:);
            eta = Vv(:).*(1 - xi);
            w   = WU(:).*WV(:).*(1 - xi);
            L   = [1 - xi - eta, xi, eta];
        end

        % ------------------------------------------------------------------
        %  Exact solution and errors
        % ------------------------------------------------------------------

        function w = exactW(obj, X)
            W = obj.q0/(4*pi^4*obj.D);
            w = W*sin(pi*X(:,1)).*sin(pi*X(:,2));
        end

        function [w, th, gth, tau] = exactAt(obj, x, y)
            % w, theta = grad w, grad theta (2x2, row = component), tau
            W   = obj.q0/(4*pi^4*obj.D);
            sx = sin(pi*x); cx = cos(pi*x); sy = sin(pi*y); cy = cos(pi*y);
            w   = W*sx*sy;
            th  = W*pi*[cx*sy; sx*cy];
            gth = W*pi^2*[-sx*sy, cx*cy; cx*cy, -sx*sy];
            tau = obj.q0/(2*pi)*[cx*sy; sx*cy];
        end

        function [xc, wC, tauC] = exactAtCentroids(obj)
            X = obj.mesh.coord; cn = obj.mesh.connec;
            xc = (X(cn(:,1),:) + X(cn(:,2),:) + X(cn(:,3),:))/3;
            wC = obj.exactW(xc);
            tauC = obj.q0/(2*pi)*[cos(pi*xc(:,1)).*sin(pi*xc(:,2)), sin(pi*xc(:,1)).*cos(pi*xc(:,2))];
        end

        function a = bendingEnergy(obj, G)
            % a(theta,theta) density for a 2x2 gradient G (row = component)
            e  = 0.5*(G + G');
            a  = (1 - obj.nu)*sum(e(:).^2) + obj.nu*trace(e)^2;
        end

        function res = computeErrors(obj, res)
            X  = obj.mesh.coord; cn = obj.mesh.connec;
            th = double(obj.thetaFun.fValues);          % nNodes x 2
            w  = double(obj.wFun.fValues);              % nNodes x 1
            tau = double(obj.tauFun.fValues);           % nElem x 2 (P0) or nNodes x 2 (P1)
            isP1 = strcmp(obj.shearSpace,'P1');
            [L, wq] = obj.triangleQuadrature(5);
            D = obj.D;
            tS = obj.tauStab; if isempty(tS), tS = zeros(size(cn,1),1); end
            s = zeros(1,20);
            for e = 1:size(cn,1)
                nd = cn(e,:); xe = X(nd,:);
                T  = [ones(3,1), xe]; C = T \ eye(3); dL = C(2:3,:);
                A2 = abs(det(T));
                Gh = th(nd,:)'*dL';                       % grad theta_h (row = component)
                gw = dL*w(nd);                            % grad w_h
                if isP1, divQh = trace(tau(nd,:)'*dL'); else, divQh = 0; end
                for g = 1:numel(wq)
                    l  = L(g,:); xg = l*xe; wd = A2*wq(g);
                    [wE, thE, gE, tE] = obj.exactAt(xg(1), xg(2));
                    wh  = l*w(nd);
                    thh = th(nd,:)'*l';
                    if isP1, Qh = tau(nd,:)'*l'; else, Qh = tau(e,:)'; end
                    gq   = obj.gW*obj.q0*pi*[cos(pi*xg(1))*sin(pi*xg(2)); sin(pi*xg(1))*cos(pi*xg(2))];
                    gh   = thh - gw + obj.gTheta*Qh - gq;         % g_h (= R_Q if uncoupled)
                    Qtot = Qh - obj.tauQ*gh;                      % Q_h + zeta*, zeta* = -tauQ g_h
                    qg   = obj.q0*sin(pi*xg(1))*sin(pi*xg(2));    % div Q = -q
                    eT2 = sum((tE - Qtot).^2);
                    s(1)  = s(1)  + (wE - wh)^2*wd;
                    s(2)  = s(2)  + wE^2*wd;
                    s(3)  = s(3)  + obj.bendingEnergy(gE - Gh)*wd;
                    s(4)  = s(4)  + obj.bendingEnergy(gE)*wd;
                    s(5)  = s(5)  + eT2*wd;
                    s(6)  = s(6)  + sum(tE.^2)*wd;
                    s(7)  = s(7)  + sum((thE - thh).^2)*wd;
                    s(8)  = s(8)  + sum(thE.^2)*wd;
                    s(9)  = s(9)  + sum((gw - thh).^2)*wd;
                    s(16) = s(16) + sum(gh.^2)*wd;
                    s(17) = s(17) + tS(e)*sum((tE - Qh).^2)*wd;
                    s(18) = s(18) + obj.tauW*(-qg - divQh)^2*wd;
                    s(19) = s(19) + tS(e)*sum(tE.^2)*wd;
                    s(20) = s(20) + obj.tauW*qg^2*wd;
                end
            end
            res.eW       = sqrt(s(1)/s(2));
            res.eTheta   = sqrt(s(3)/s(4));
            res.eTau     = sqrt(s(5)/s(6));
            res.eThetaL2 = sqrt(s(7)/s(8));
            res.eKirch   = sqrt(s(9)/s(8));
            res.ePhi     = sqrt((D*s(3) + obj.tauQ*s(16) + s(17) + s(18))/(D*s(4) + s(19) + s(20)));
            [~, iC] = min(sum((X - 0.5).^2, 2));
            wCex = obj.exactW([0.5 0.5]);
            res.eWc = abs(w(iC) - wCex)/wCex;
        end

        function printLine(obj, res)
            fprintf('[%-9s] h = %.4f  c = %8.4g  ePhi = %.3e  eC = %+.3e  eTheta = %.3e  eThetaL2 = %.3e  eKirch = %.3e  eTau = %.3e  eW = %.3e\n', ...
                    res.type, res.h, res.c, res.ePhi, res.eC, res.eTheta, res.eThetaL2, res.eKirch, res.eTau, res.eW);
        end

        % ------------------------------------------------------------------
        %  Boundary conditions (built by hand: different rotation components
        %  are fixed on different edges) and reduction
        % ------------------------------------------------------------------

        function createBoundaryConditions(obj)
            TOL = 1e-12;
            X = obj.mesh.coord;
            onX = abs(X(:,1)) < TOL | abs(X(:,1) - 1) < TOL;   % x = 0, 1
            onY = abs(X(:,2)) < TOL | abs(X(:,2) - 1) < TOL;   % y = 0, 1
            nodes = (1:size(X,1))';

            % w = 0 on the whole boundary
            obj.bcW = obj.createBC(obj.wFun.nDofs, nodes(onX | onY));
            % theta: dofs ordered node by node (theta_x, theta_y)
            %   x = 0,1 -> theta_y = 0 ;  y = 0,1 -> theta_x = 0
            dofT = [2*nodes(onX); 2*nodes(onY) - 1];
            obj.bcT = obj.createBC(obj.thetaFun.nDofs, unique(dofT));
            % multiplier: all dofs free
            obj.bcTau = obj.createBC(obj.tauFun.nDofs, []);
        end

        function bc = createBC(obj, nDofs, dirDofs)
            bc.dirichletFun.nDofs = nDofs;
            bc.dirichlet_dofs     = dirDofs(:);
            bc.dirichlet_vals     = zeros(numel(dirDofs),1);
            bc.free_dofs          = setdiff(1:nDofs, dirDofs);
        end

        function fD = computeFreeDofs(obj,bC)
            dofs = 1:bC.dirichletFun.nDofs;
            fD   = setdiff(dofs,bC.dirichlet_dofs);
        end

        function LHSred = reduceMatrix(obj,LHS,bcV,bcU)
            fdofV = obj.computeFreeDofs(bcV);
            fdofU = obj.computeFreeDofs(bcU);
            LHSred = LHS(fdofV,fdofU);
        end

        function RHSred = reduceVector(obj,RHS,bc)
            fdofV = obj.computeFreeDofs(bc);
            RHSred = RHS(fdofV,1);
        end

    end

end
