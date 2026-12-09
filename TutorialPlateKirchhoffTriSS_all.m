classdef TutorialPlateKirchhoffTriSS_all < handle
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
    %   theta, w : P1 (triangles)     tau (shear force, multiplier) : P0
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
    %   'residual' : Alex's term with tauStab = c h^2 / D  (or c h / D with tauPower = 1).
    %                tauPower is the 3rd argument of the constructor / 4th of convergenceStudy:
    %                tauPower = 2 keeps tau ~ h^2 (Alex): locking plateau for fixed c;
    %                tauPower = 1 gives tau ~ h: no locking, first-order convergence.
    %                c = [] -> c from the bubble: tauStab = 1/L,
    %                L = max eig(K_ff, M_ff) for the cubic bubble b = 27 l1 l2 l3
    %   'bubble'   : exact condensation of the same bubble (static condensation)
    %   'vms'      : ASGS-VMS on ALL variables, one tau per variable (09/12/2026).
    %                c = [cTheta cW cQ]:
    %                  tauTheta = cTheta h^2/D   (moment eq.   -> theta')
    %                  tauW     = cW     h^4/D   (vertical eq. -> w')
    %                  tauQ     = cQ     D/h^2   (compatibility grad w - theta -> Q')
    %                Terms added to Galerkin (symmetric form, Q row = compatibility):
    %                  Q-Q block :  -tauTheta (Q, dQ) - tauW (div Q, div dQ)
    %                  primal    :  +tauQ (theta - grad w, dtheta - grad dw)
    %                  RHS Q row :  +tauW (q, div dQ)
    %                With P0 shear div Q = 0 in each element: the tauW terms vanish.
    %                Shear space: 4th argument of the constructor, 'P0' (default) or 'P1'
    %                (equal order theta, w, Q P1, where all three terms are active).
    %
    % Errors (relative, w.r.t. the exact solution):
    %   eW     = ||w - w_h|| / ||w||                                  (L2)
    %   eTheta = sqrt(a(theta - theta_h)) / sqrt(a(theta))           (energy)
    %   eTau   = ||tau - tau_h|| / ||tau||                            (L2)
    %   E      = sqrt( D a(e_theta) + sum_K h^2/D ||e_tau||^2_K ) / (same on the exact)
    %            mesh-dependent norm, as E^2 = nu||grad e_u||^2 + tau||grad e_p||^2 for Stokes
    %   eWc    = |w_h(0.5,0.5) - w(0.5,0.5)| / w(0.5,0.5)
    % (To avoid confusion: tau is the shear force, tauStab the parameter.)

    properties (Access = public)
        results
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
        tauPower            % tauStab = c h^tauPower / D   (2 = Alex's scaling, 1 = tau ~ h)
        shearOrder          % 'P0' (default) or 'P1' for the shear force Q
        tauVMS              % [tauTheta tauW tauQ] of the last 'vms' case
    end

    methods (Access = public)

        function obj = TutorialPlateKirchhoffTriSS_all(n, verbose, tauPower, shearOrder)
            if nargin < 1, n = 17; end
            if nargin < 2, verbose = true; end
            if nargin < 3 || isempty(tauPower), tauPower = 2; end
            if nargin < 4, shearOrder = 'P0'; end
            obj.verbose    = verbose;
            obj.tauPower   = tauPower;
            obj.shearOrder = shearOrder;
            obj.createMesh(n)
            obj.createMaterialProperties()
            obj.createSolutionField()
            obj.createBoundaryConditions()
        end

        function res = solveCase(obj, type, c)
            if nargin < 3, c = []; end
            LHS = obj.createLHS(type, c);
            RHS = obj.galerkinBlocks.RHS;
            if strcmp(type, 'vms') && strcmp(obj.shearOrder, 'P1')
                % +tauW (q, div dQ) in the Q rows
                nQ = numel(obj.galerkinBlocks.FQ);
                RHS(end-nQ+1:end) = RHS(end-nQ+1:end) + obj.tauVMS(2)*obj.galerkinBlocks.FQ;
            end

            res = struct('type', type, 'h', obj.h, 'cInput', NaN, 'c', NaN, ...
                         'cVMS', [NaN NaN NaN], 'shear', obj.shearOrder, ...
                         'nullDim', NaN, 'rcond', NaN, 'E', NaN, 'eTheta', NaN, ...
                         'eTau', NaN, 'eW', NaN, 'eWc', NaN);
            if strcmp(type, 'residual')
                if isempty(c), res.cInput = -1; else, res.cInput = c; end
            end
            if strcmp(type, 'vms'), res.cVMS = c; end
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

            D = obj.D;
            if strcmp(type, 'vms')
                res.c = c(1);                                % cTheta (tauTheta = c h^2/D)
            else
                res.c = obj.tauStab(1)*D/obj.h^obj.tauPower;   % c actually used (uniform mesh)
            end
            res = obj.computeErrors(res);
            obj.printLine(res);
            obj.results = res;
        end

        function plotResults(obj, type)
            X   = obj.mesh.coord;
            cn  = obj.mesh.connec;
            w   = double(obj.wFun.fValues);
            tau = double(obj.tauFun.fValues);            % nElem x 2 (P0) or nNodes x 2 (P1)
            if strcmp(obj.shearOrder, 'P1')
                fc = 'interp';
                tauEx = obj.q0/(2*pi)*[cos(pi*X(:,1)).*sin(pi*X(:,2)), sin(pi*X(:,1)).*cos(pi*X(:,2))];
            else
                fc = 'flat';
                [~, ~, tauEx] = obj.exactAtCentroids();
            end

            figure('Name', ['Kirchhoff SS tria - ' type], 'Position', [100 100 1300 650])
            subplot(2,3,1)
            patch('Faces', cn, 'Vertices', X, 'FaceVertexCData', w, ...
                  'FaceColor', 'interp', 'EdgeColor', [0.7 0.7 0.7]);
            axis equal tight; colorbar; title(['w_h - ' type])
            subplot(2,3,2)
            patch('Faces', cn, 'Vertices', X, 'FaceVertexCData', tau(:,1), ...
                  'FaceColor', fc, 'EdgeColor', [0.7 0.7 0.7]);
            axis equal tight; colorbar; title(['\tau_{x,h} - ' type])
            subplot(2,3,3)
            patch('Faces', cn, 'Vertices', X, 'FaceVertexCData', tau(:,2), ...
                  'FaceColor', fc, 'EdgeColor', [0.7 0.7 0.7]);
            axis equal tight; colorbar; title(['\tau_{y,h} - ' type])
            subplot(2,3,4)
            patch('Faces', cn, 'Vertices', X, 'FaceVertexCData', obj.exactW(X), ...
                  'FaceColor', 'interp', 'EdgeColor', 'none');
            axis equal tight; colorbar; title('w exact')
            subplot(2,3,5)
            patch('Faces', cn, 'Vertices', X, 'FaceVertexCData', tauEx(:,1), ...
                  'FaceColor', fc, 'EdgeColor', 'none');
            axis equal tight; colorbar; title('\tau_x exact')
            subplot(2,3,6)
            patch('Faces', cn, 'Vertices', X, 'FaceVertexCData', tauEx(:,2), ...
                  'FaceColor', fc, 'EdgeColor', 'none');
            axis equal tight; colorbar; title('\tau_y exact')
        end

    end

    methods (Static, Access = public)

        function T = convergenceStudy(nList, cList, doPlot, tauPower)
            % Runs galerkin, residual (bubble c and every c in cList) and bubble
            % on every mesh in nList. Returns a table-like struct array and
            % plots E vs h (one curve per case) and E vs c (fixed h).
            if nargin < 3, doPlot = true; end
            if nargin < 4, tauPower = 2; end
            T = [];
            for n = nList
                obj = TutorialPlateKirchhoffTriSS(n, false, tauPower);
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

        function T = vmsStudy(nList, cases, shearOrder, doPlot)
            % VMS on all variables. cases = rows [cTheta cW cQ]; shearOrder 'P0' or 'P1'.
            % Prints one line per case and mesh, the rates between the two finest
            % meshes, and plots eW, eTheta, eTau vs h.
            if nargin < 3, shearOrder = 'P1'; end
            if nargin < 4, doPlot = true; end
            T = [];
            for n = nList
                obj = TutorialPlateKirchhoffTriSS_all(n, false, 2, shearOrder);
                fprintf('\n=== %s shear, n = %d nodes per side, h = %.4f ===\n', shearOrder, n, 1/(n-1));
                for k = 1:size(cases,1)
                    fprintf('c = [%g %g %g]  ', cases(k,:));
                    r = obj.solveCase('vms', cases(k,:));
                    T = [T, r];
                end
            end
            fprintf('\nRates between the two finest meshes (eW, eTheta, eTau):\n');
            for k = 1:size(cases,1)
                Tk = T(k:size(cases,1):end);
                a = Tk(end-1); b = Tk(end);
                s = @(f) log(a.(f)/b.(f))/log(a.h/b.h);
                fprintf('  c = [%5g %5g %5g]   %5.2f  %5.2f  %5.2f\n', cases(k,:), s('eW'), s('eTheta'), s('eTau'));
            end
            if doPlot
                figure('Name', ['Kirchhoff SS - VMS all variables, ' shearOrder], 'Position', [100 100 1300 520])
                fields = {'eW', 'eTheta', 'eTau'};
                names  = {'||w - w_h|| / ||w||', 'energy error \theta', '||Q - Q_h|| / ||Q||'};
                mk = {'o', 's', '^', 'd', 'v', 'p'};        % different markers: overlapping curves stay visible
                lbl = cell(1, size(cases,1));
                for k = 1:size(cases,1)
                    lbl{k} = TutorialPlateKirchhoffTriSS.vmsLabel(cases(k,:));
                end
                hs = unique([T.h]);
                % tiledlayout (MATLAB R2020b+): one legend in its own tile below the 3 panels
                tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
                for p = 1:3
                    nexttile(tl);
                    for k = 1:size(cases,1)
                        Tk = T(k:size(cases,1):end);
                        hl(k) = loglog([Tk.h], [Tk.(fields{p})], ['-' mk{1+mod(k-1,numel(mk))}], ...
                                       'LineWidth', 1.5, 'MarkerSize', 9 - k); hold on
                    end
                    y1 = 0.5*hs/max(hs); y2 = 0.08*(hs/max(hs)).^2;
                    loglog(hs, y1, 'k:'); loglog(hs, y2, 'k:');
                    text(min(hs), y1(1), ' slope 1', 'VerticalAlignment', 'bottom', 'Color', [0.4 0.4 0.4]);
                    text(min(hs), y2(1), ' slope 2', 'VerticalAlignment', 'top', 'Color', [0.4 0.4 0.4]);
                    grid on; xlabel('h'); title(names{p});
                end
                lg = legend(hl, lbl, 'Orientation', 'horizontal', 'NumColumns', min(2, numel(lbl)));
                lg.Layout.Tile = 'south';
                title(tl, sprintf('%s shear:  \\tau_\\theta = c_\\theta h^2/D,  \\tau_w = c_w h^4/D,  \\tau_Q = c_Q D/h^2', shearOrder));
            end
        end

        function s = vmsLabel(c)
            % readable legend entry: which subscales are active
            parts = {};
            if c(1) ~= 0, parts{end+1} = sprintf('\\tau_\\theta (c=%g)', c(1)); end
            if c(2) ~= 0, parts{end+1} = sprintf('\\tau_w (c=%g)', c(2)); end
            if c(3) ~= 0, parts{end+1} = sprintf('\\tau_Q (c=%g)', c(3)); end
            if isempty(parts), s = 'Galerkin'; else, s = strjoin(parts, ' + '); end
        end

        function printSlopes(T, cList)
            fprintf('\nConvergence rates between the two finest meshes (E, eTheta, eTau, eW):\n');
            labels = [{'galerkin', 'residual (bubble c)', 'bubble'}, ...
                      arrayfun(@(c) sprintf('residual c = %g', c), cList, 'UniformOutput', false)];
            for k = 1:numel(labels)
                Tk = TutorialPlateKirchhoffTriSS.selectCase(T, k, cList);
                Tk = Tk(~isnan([Tk.E]));
                if numel(Tk) < 2, fprintf('  %-22s  (not enough meshes)\n', labels{k}); continue; end
                a = Tk(end-1); b = Tk(end);
                s = @(f) log(a.(f)/b.(f))/log(a.h/b.h);
                fprintf('  %-22s  %5.2f  %5.2f  %5.2f  %5.2f\n', labels{k}, ...
                        s('E'), s('eTheta'), s('eTau'), s('eW'));
            end
        end

        function plotConvergence(T, cList)
            labels = [{'Galerkin', 'Residual, c bubble', 'Bubble (exact cond.)'}, ...
                      arrayfun(@(c) sprintf('Residual, c = %g', c), cList, 'UniformOutput', false)];
            styles = {'ks-', 'bo-', 'r^-'};
            figure('Name', 'Kirchhoff SS - convergence', 'Position', [100 100 1300 450])
            fields = {'E', 'eTau', 'eW'};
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
            loglog(cs, [TF(idx).E], 'o-'); hold on; grid on
            TB = T(abs([T.h] - hF) < 1e-12 & strcmp({T.type}, 'bubble'));
            if ~isempty(TB)
                loglog(TB.c, TB.E, 'r^', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
                legend('Residual (Alex)', 'Bubble (equivalent c)', 'Location', 'best');
            end
            xlabel('c  (\tau_{stab} = c h^2 / D)'); ylabel('E');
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
           obj.tauFun   = LagrangianFunction.create(obj.mesh,2,obj.shearOrder);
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

        function LHS = createLHS(obj, type, c)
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
                case 'residual'
                    if strcmp(obj.shearOrder, 'P1')
                        error('residual/bubble assume P0 shear: use ''vms'' with P1 shear');
                    end
                    Ktautau = obj.createResidualTerm(c);
                case 'bubble'
                    Ktautau = obj.createBubbleCondensation();
                case 'vms'
                    Ktautau = obj.createVMSTerm(c);
            end
            Ktautau = obj.reduceMatrix(Ktautau,obj.bcTau,obj.bcTau);

            nTheta = length(obj.computeFreeDofs(obj.bcT));
            nW     = length(obj.computeFreeDofs(obj.bcW));
            Zthetaw = sparse(nTheta,nW);
            Zww     = sparse(nW,nW);

            if strcmp(type, 'vms')
                % +tauQ (theta - grad w, dtheta - grad dw): shear penalty on the primal block
                G  = obj.galerkinBlocks;
                tQ = obj.tauVMS(3);
                Ktheta  = Ktheta + tQ*G.Mthetatheta;
                Zthetaw = -tQ*G.Cwtheta';
                Zww     =  tQ*G.Kww;
            end

            LHS = [Ktheta       Zthetaw   -Mthetatau;
                   Zthetaw'     Zww       Nwtau;
                   -Mthetatau'  Nwtau'    Ktautau];
        end

        function Ktautau = createVMSTerm(obj, c)
            % ASGS-VMS on all variables, c = [cTheta cW cQ] (see header).
            %   tauTheta = cTheta h^2/D,  tauW = cW h^4/D,  tauQ = cQ D/h^2
            % Q-Q block: -tauTheta (Q,dQ) - tauW (div Q, div dQ).
            % The primal part (tauQ) is added in createLHS.
            if numel(c) < 3, c(end+1:3) = 0; end
            h = obj.h; D = obj.D;
            obj.tauVMS = [c(1)*h^2/D, c(2)*h^4/D, c(3)*D/h^2];
            G = obj.galerkinBlocks;
            Ktautau = -obj.tauVMS(1)*G.MQQ;
            if strcmp(obj.shearOrder, 'P1')
                Ktautau = Ktautau - obj.tauVMS(2)*G.DQQ;
            end
            obj.tauStab = obj.tauVMS(1)*ones(size(obj.mesh.connec,1),1);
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

            % ---- blocks for the VMS terms on all variables ('vms') ----
            % (theta, dtheta)
            f = @(u,v) DP(v,u);
            M = IntegrateLHS(f,obj.thetaFun,obj.thetaFun,obj.mesh,'Domain',2);
            G.Mthetatheta = obj.reduceMatrix(M,obj.bcT,obj.bcT);
            % (theta, grad dw): rows w, columns theta
            f = @(u,v) DP(Grad(v),u);
            C = IntegrateLHS(f,obj.wFun,obj.thetaFun,obj.mesh,'Domain',2);
            G.Cwtheta = obj.reduceMatrix(C,obj.bcW,obj.bcT);
            % (grad w, grad dw)
            f = @(u,v) DP(Grad(v),Grad(u));
            K = IntegrateLHS(f,obj.wFun,obj.wFun,obj.mesh,'Domain',2);
            G.Kww = obj.reduceMatrix(K,obj.bcW,obj.bcW);
            % (Q, dQ)
            f = @(u,v) DP(v,u);
            M = IntegrateLHS(f,obj.tauFun,obj.tauFun,obj.mesh,'Domain',2);
            G.MQQ = obj.reduceMatrix(M,obj.bcTau,obj.bcTau);
            if strcmp(obj.shearOrder, 'P1')
                % (div Q, div dQ) and (q, div dQ); zero for P0 shear
                Id = ConstantFunction.create(eye(2), obj.mesh);
                f = @(u,v) DDP(SymGrad(v),Id).*DDP(SymGrad(u),Id);
                K = IntegrateLHS(f,obj.tauFun,obj.tauFun,obj.mesh,'Domain',2);
                G.DQQ = obj.reduceMatrix(K,obj.bcTau,obj.bcTau);
                q0 = obj.q0;
                q  = AnalyticalFunction.create(@(x) q0*sin(pi*x(1,:,:)).*sin(pi*x(2,:,:)), obj.mesh);
                fq = @(v) q.*DDP(SymGrad(v),Id);
                FQ = IntegrateRHS(fq,obj.tauFun,obj.mesh,'Domain',4);
                G.FQ = obj.reduceVector(FQ,obj.bcTau);
            else
                G.DQQ = sparse(size(G.MQQ,1),size(G.MQQ,2));
                G.FQ  = zeros(size(G.MQQ,1),1);
            end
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
            % -tauStab (tau, dtau)_K, tauStab = c h^2/D (c = [] -> 1/L of the bubble)
            nElem  = size(obj.mesh.connec,1);
            dofTau = obj.tauFun.getDofConnec();
            vals   = zeros(obj.tauFun.nDofs,1);
            obj.tauStab = zeros(nElem,1);
            for e = 1:nElem
                [Kff, Mff, ~, A2] = obj.bubbleBlocks(e);
                if isempty(c)
                    L = max(eig(Kff, Mff));
                    obj.tauStab(e) = 1/L;
                else
                    obj.tauStab(e) = c*obj.h^obj.tauPower/obj.D;
                end
                vals(dofTau(e,:)) = -obj.tauStab(e)*A2/2;    % -tauStab |K| per component
            end
            Ktautau = spdiags(vals, 0, obj.tauFun.nDofs, obj.tauFun.nDofs);
        end

        function Ktautau = createBubbleCondensation(obj)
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
            tau = double(obj.tauFun.fValues);           % nElem x 2
            [L, wq] = obj.triangleQuadrature(5);
            D = obj.D; h2 = obj.h^2;
            isP1 = strcmp(obj.shearOrder, 'P1');
            s = zeros(1,8);   % [eW2 W2 eA A eT2 T2 eTh2 Th2]
            for e = 1:size(cn,1)
                nd = cn(e,:); xe = X(nd,:);
                T  = [ones(3,1), xe]; C = T \ eye(3); dL = C(2:3,:);
                A2 = abs(det(T));
                Gh = th(nd,:)'*dL';                       % grad theta_h (row = component)
                for g = 1:numel(wq)
                    l  = L(g,:); xg = l*xe; wd = A2*wq(g);
                    [wE, ~, gE, tE] = obj.exactAt(xg(1), xg(2));
                    wh = l*w(nd);
                    s(1) = s(1) + (wE - wh)^2*wd;
                    s(2) = s(2) + wE^2*wd;
                    s(3) = s(3) + obj.bendingEnergy(gE - Gh)*wd;
                    s(4) = s(4) + obj.bendingEnergy(gE)*wd;
                    if isP1, tH = (l*tau(nd,:))'; else, tH = tau(e,:)'; end
                    s(5) = s(5) + sum((tE - tH).^2)*wd;
                    s(6) = s(6) + sum(tE.^2)*wd;
                end
            end
            res.eW     = sqrt(s(1)/s(2));
            res.eTheta = sqrt(s(3)/s(4));
            res.eTau   = sqrt(s(5)/s(6));
            res.E      = sqrt((D*s(3) + h2/D*s(5))/(D*s(4) + h2/D*s(6)));
            [~, iC] = min(sum((X - 0.5).^2, 2));
            wCex = obj.exactW([0.5 0.5]);
            res.eWc = abs(w(iC) - wCex)/wCex;
        end

        function printLine(obj, res)
            fprintf('[%-8s] h = %.4f  c = %8.4g  null = %3g  E = %.3e  eTheta = %.3e  eTau = %.3e  eW = %.3e  eW(centre) = %.3e\n', ...
                    res.type, res.h, res.c, res.nullDim, res.E, res.eTheta, res.eTau, res.eW, res.eWc);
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
