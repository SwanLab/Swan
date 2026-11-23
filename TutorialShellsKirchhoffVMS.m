classdef TutorialShellsKirchhoffVMS < handle
    % Kirchhoff plate, mixed form with Lagrange multiplier (same structure
    % as TutorialShellsKirchhoff), plus VMS stabilization:
    %
    %   D (eps(theta), eps(dtheta)) - (tau, dtheta)  = (m, dtheta)
    %                                 (tau, grad dw) = (q, dw)
    %  -(theta, dtau) + (grad w, dtau)               = 0      (theta = grad w)
    %
    %   theta, w : Q1      tau (shear force, multiplier) : Q0
    %   clamped square plate (w = 0, theta = 0 on the boundary), q = 1
    %
    % Cases (same idea as TutorialMixedStokes2D):
    %   'galerkin' : no stabilization (zero tau-tau block), pinv
    %   'bubble'   : rotations enriched with one bubble per component,
    %                b = (1-xi^2)(1-eta^2), exact condensation (Schur complement)
    %   'min'      : fine space {b N1, b N2, b N3, b N4} per component,
    %                K_ff ~ tau^-1 M_ff with tau = 1/lambda_min (also 'mean', 'max';
    %                'exact' = exact condensation in the same 4-mode space)
    %
    % Condensation of the fine rotations theta' (fine row:
    %   K_fc theta + K_ff theta' - M_ft tau = 0):
    %   theta' = A (-K_fc theta + M_ft tau),  A = K_ff^-1  or  tau M_ff^-1
    %   theta-theta : - K_cf A K_fc        theta-tau : + K_cf A M_ft
    %   tau-theta   : + M_ft' A K_fc       tau-tau   : - M_ft' A M_ft  (fills the block)

    properties (Access = private)
        mesh
        young
        area
        shear
        inertia
        uFun
        thetaFun
        wFun
        tauFun
        bcU,bcT,bcW,bcTau
        tauStab
    end

    methods (Access = public)

        function obj = TutorialShellsKirchhoffVMS()
            obj.createMesh()
            obj.createMaterialProperties()
            obj.createSolutionField()
            obj.createBoundaryConditions()

            obj.solveCase('galerkin');
            obj.solveCase('bubble');
            obj.solveCase('min');
        end

    end

    methods (Access = private)

        function createMesh(obj)
          %obj.mesh = UnitTriangleMesh(30,30);
          obj.mesh = UnitQuadMesh(16,16);          % 16 x 16 elements
        end

        function createSolutionField(obj)
           obj.uFun     = LagrangianFunction.create(obj.mesh,2,'P1');
           obj.thetaFun = LagrangianFunction.create(obj.mesh,2,'P1');
           obj.wFun     = LagrangianFunction.create(obj.mesh,1,'P1');
           obj.tauFun   = LagrangianFunction.create(obj.mesh,2,'P0');
        end

        function createMaterialProperties(obj)
          E = 1/(1-0.3^2);
          obj.young   = ConstantFunction.create(E,obj.mesh);
          obj.area    = ConstantFunction.create(1,obj.mesh);
          obj.shear   = ConstantFunction.create(1,obj.mesh);
          obj.inertia = ConstantFunction.create(1/12,obj.mesh);
        end

        % ------------------------------------------------------------------
        %  Solve one case
        % ------------------------------------------------------------------

        function solveCase(obj, type)
            LHS = obj.createLHS(type);
            RHS = obj.createRHS();

            if strcmp(type, 'galerkin')
                Nker = null(full(LHS));                  % spurious modes (kernel)
                fprintf('\n[%s] rcond = %.2e  null dim = %d\n', type, rcond(full(LHS)), size(Nker,2));
                x0 = pinv(full(LHS))*RHS;                % minimum-norm solution (hides the modes)

                % Any x0 + Nker*c solves the system equally well: add a random
                % combination of spurious modes with the amplitude of the true shear
                iTau = numel(RHS) - length(obj.computeFreeDofs(obj.bcTau)) + (1:length(obj.computeFreeDofs(obj.bcTau)));
                rng(0);
                xk = Nker*randn(size(Nker,2),1);
                x  = x0 + xk*(max(abs(x0(iTau)))/max(abs(xk(iTau))));
                fprintf('[%s] residual: min-norm solution = %.2e, with spurious modes = %.2e\n', ...
                        type, norm(LHS*x0 - RHS), norm(LHS*x - RHS));
                obj.plotSpuriousModes(Nker, 3);
            else
                fprintf('\n[%s] rcond = %.2e\n', type, rcond(full(LHS)));
                x = LHS\RHS;
            end

            nTheta = length(obj.computeFreeDofs(obj.bcT));
            nU     = length(obj.computeFreeDofs(obj.bcU));
            nW     = length(obj.computeFreeDofs(obj.bcW));
            nTau   = length(obj.computeFreeDofs(obj.bcTau));

            uF      = x(1:nU,1);
            tF      = x((nU+1):(nU+nTheta),1);
            wF      = x((nU+nTheta+1):(nU+nTheta+nW),1);
            tauF    = x((nU+nTheta+nW+1):(nU+nTheta+nW+nTau),1);

            dofFT   = obj.computeFreeDofs(obj.bcT);
            dofFU   = obj.computeFreeDofs(obj.bcU);
            dofFW   = obj.computeFreeDofs(obj.bcW);
            dofFTau = obj.computeFreeDofs(obj.bcTau);

            uT = zeros(obj.uFun.nDofs,1);
            uT(dofFU,1) = uF;
            uT = reshape(uT,obj.uFun.ndimf,[])';
            obj.uFun.setFValues(uT);

            thetaT = zeros(obj.thetaFun.nDofs,1);
            thetaT(dofFT,1) = tF;
            thetaT = reshape(thetaT,obj.thetaFun.ndimf,[])';
            obj.thetaFun.setFValues(thetaT);

            wT = zeros(obj.wFun.nDofs,1);
            wT(dofFW,1) = wF;
            wT = reshape(wT,[], obj.wFun.ndimf);
            obj.wFun.setFValues(wT);

            tauT = zeros(obj.tauFun.nDofs,1);
            tauT(dofFTau,1) = tauF;
            tauT = reshape(tauT,obj.tauFun.ndimf,[])';
            obj.tauFun.setFValues(tauT);

            obj.printResults(type);
            obj.plotResults(type);
        end

        % ------------------------------------------------------------------
        %  LHS: Galerkin blocks (as in TutorialShellsKirchhoff) + VMS terms
        % ------------------------------------------------------------------

        function LHS = createLHS(obj, type)
            E = obj.young;
            A = obj.area;
            f = @(u,v) E.*A.*DDP(SymGrad(v),SymGrad(u));
            Ku = IntegrateLHS(f,obj.uFun,obj.uFun,obj.mesh,'Domain',2);
            Ku = obj.reduceMatrix(Ku,obj.bcU,obj.bcU);

            E = obj.young;
            I = obj.inertia;
            f = @(u,v) E.*I.*DDP(SymGrad(v),SymGrad(u));
            Ktheta = IntegrateLHS(f,obj.thetaFun,obj.thetaFun,obj.mesh,'Domain',2);

            f = @(u,v) DP(v,u);
            Mthetatau = IntegrateLHS(f,obj.thetaFun,obj.tauFun,obj.mesh,'Domain',2);

            f = @(u,v) DP(u,Grad(v));
            Nwtau = IntegrateLHS(f,obj.wFun,obj.tauFun,obj.mesh,'Domain',2);

            nTauDofs = obj.tauFun.nDofs;
            Ktautau  = sparse(nTauDofs, nTauDofs);
            Ktt      = sparse(obj.thetaFun.nDofs, nTauDofs);   % VMS theta-tau
            Kts      = sparse(nTauDofs, obj.thetaFun.nDofs);   % VMS tau-theta

            if ~strcmp(type, 'galerkin')
                [Sthth, Sthtau, Staut, Staustau] = obj.createSubscaleCondensation(type);
                Ktheta  = Ktheta  + Sthth;
                Ktt     = Sthtau;
                Kts     = Staut;
                Ktautau = Staustau;
            end

            Ktheta    = obj.reduceMatrix(Ktheta,obj.bcT,obj.bcT);
            Mthetatau = obj.reduceMatrix(Mthetatau,obj.bcT,obj.bcTau);
            Ktt       = obj.reduceMatrix(Ktt,obj.bcT,obj.bcTau);
            Kts       = obj.reduceMatrix(Kts,obj.bcTau,obj.bcT);
            Nwtau     = obj.reduceMatrix(Nwtau,obj.bcW,obj.bcTau);
            Ktautau   = obj.reduceMatrix(Ktautau,obj.bcTau,obj.bcTau);

            nTheta = length(obj.computeFreeDofs(obj.bcT));
            nU     = length(obj.computeFreeDofs(obj.bcU));
            nW     = length(obj.computeFreeDofs(obj.bcW));
            nTau   = length(obj.computeFreeDofs(obj.bcTau));

            Zut     = sparse(nU,nTheta);
            Zuw     = sparse(nU,nW);
            Zutau   = sparse(nU,nTau);
            Zthetaw = sparse(nTheta,nW);
            Zww     = sparse(nW,nW);

            LHS = [Ku     Zut                   Zuw       Zutau;
                   Zut'   Ktheta                Zthetaw   -Mthetatau+Ktt;
                   Zuw'   Zthetaw'              Zww       Nwtau;
                   Zutau' -Mthetatau'+Kts       Nwtau'    Ktautau];
        end

        function RHS = createRHS(obj)
            p = ConstantFunction.create([0 0],obj.mesh);
            m = ConstantFunction.create([0 0],obj.mesh);
            q = ConstantFunction.create(1,obj.mesh);

            fu = @(v) DP(p,v);
            RHSu = IntegrateRHS(fu,obj.uFun,obj.mesh,'Domain',2);
            RHSu = obj.reduceVector(RHSu,obj.bcU);

            ftheta   = @(v) DP(m,v);
            RHStheta = IntegrateRHS(ftheta,obj.thetaFun,obj.mesh,'Domain',2);
            RHStheta = obj.reduceVector(RHStheta,obj.bcT);

            fw = @(v) q.*v;
            RHSw = IntegrateRHS(fw,obj.wFun,obj.mesh,'Domain',2);
            RHSw = obj.reduceVector(RHSw,obj.bcW);

            nTau   = length(obj.computeFreeDofs(obj.bcTau));
            RHStau = zeros(nTau,1);

            % m = 0: the fine (subscale) row has no load, so no extra RHS terms
            RHS = [RHSu;RHStheta;RHSw;RHStau];
        end

        % ------------------------------------------------------------------
        %  VMS: subscale rotations, condensed element by element
        % ------------------------------------------------------------------

        function [Sthth, Sthtau, Staut, Staustau] = createSubscaleCondensation(obj, type)
            D      = obj.young.constant*obj.inertia.constant;   % bending stiffness
            coord  = obj.mesh.coord;
            connec = obj.mesh.connec;
            nElem  = size(connec,1);
            dofTh  = obj.thetaFun.getDofConnec();               % nElem x 8 (node-major)
            dofTau = obj.tauFun.getDofConnec();                 % nElem x 2
            nTh    = obj.thetaFun.nDofs;
            nTau   = obj.tauFun.nDofs;

            [xiG, etaG, wG] = obj.gaussSquare(4);              % 4x4 Gauss on [-1,1]^2

            I1 = zeros(64*nElem,1); J1 = I1; V1 = I1;          % theta-theta
            I2 = zeros(16*nElem,1); J2 = I2; V2 = I2;          % theta-tau
            I3 = zeros(4*nElem,1);  J3 = I3; V3 = I3;          % tau-tau
            obj.tauStab = zeros(nElem,1);

            for e = 1:nElem
                xe = coord(connec(e,:),:);                      % 4 x 2

                Kcf = []; Kff = 0; Mff = 0; Mft = 0;
                for g = 1:numel(wG)
                    [N, dNdx, detJ] = obj.shapeQ1(xiG(g), etaG(g), xe);
                    [phi, dphi]     = obj.fineModesQuad(xiG(g), etaG(g), N, dNdx, xe, type);
                    Bc = obj.strainMatrix(N,   dNdx);           % 3 x 8
                    Bf = obj.strainMatrix(phi, dphi);           % 3 x 2m
                    Pf = kron(phi, eye(2));                     % 2 x 2m  (fine rotation values)
                    wd = wG(g)*detJ;
                    if isempty(Kcf); Kcf = zeros(8, size(Bf,2)); end
                    Kcf = Kcf + D*(Bc'*Bf)*wd;
                    Kff = Kff + D*(Bf'*Bf)*wd;
                    Mff = Mff + (Pf'*Pf)*wd;
                    Mft = Mft + Pf'*wd;                         % (tau, dtheta'), tau constant
                end

                switch type
                    case {'bubble','exact'}
                        Aop = inv(Kff);
                    otherwise
                        lam = eig(Kff, Mff);
                        switch type
                            case 'min';  t = 1/min(lam);
                            case 'mean'; t = 2/(min(lam) + max(lam));
                            case 'max';  t = 1/max(lam);
                        end
                        obj.tauStab(e) = t;
                        Aop = t*inv(Mff);
                end

                Se_thth  = -Kcf*Aop*Kcf';                       % 8 x 8
                Se_thtau =  Kcf*Aop*Mft;                        % 8 x 2
                Se_tt    = -Mft'*Aop*Mft;                       % 2 x 2

                dTh = dofTh(e,:); dT = dofTau(e,:);
                [jj, ii] = meshgrid(dTh, dTh);
                k = 64*(e-1) + (1:64); I1(k) = ii(:); J1(k) = jj(:); V1(k) = Se_thth(:);
                [jj, ii] = meshgrid(dT, dTh);
                k = 16*(e-1) + (1:16); I2(k) = ii(:); J2(k) = jj(:); V2(k) = Se_thtau(:);
                [jj, ii] = meshgrid(dT, dT);
                k = 4*(e-1) + (1:4);   I3(k) = ii(:); J3(k) = jj(:); V3(k) = Se_tt(:);
            end
            Sthth    = sparse(I1, J1, V1, nTh, nTh);
            Sthtau   = sparse(I2, J2, V2, nTh, nTau);
            Staut    = Sthtau';
            Staustau = sparse(I3, J3, V3, nTau, nTau);
        end

        function [N, dNdx, detJ] = shapeQ1(~, xi, eta, xe)
            % Q1 on [-1,1]^2, nodes (-1,-1),(1,-1),(1,1),(-1,1) (Swan ordering)
            N    = 0.25*[(1-xi)*(1-eta), (1+xi)*(1-eta), (1+xi)*(1+eta), (1-xi)*(1+eta)];
            dNr  = 0.25*[-(1-eta),  (1-eta), (1+eta), -(1+eta);
                         -(1-xi),  -(1+xi),  (1+xi),   (1-xi)];
            J    = dNr*xe;                                       % 2 x 2
            detJ = abs(det(J));
            dNdx = J \ dNr;                                      % 2 x 4
        end

        function [phi, dphi] = fineModesQuad(~, xi, eta, N, dNdx, xe, type)
            % bubble b = (1-xi^2)(1-eta^2), equal to 1 at the centre, 0 on dK
            b    = (1-xi^2)*(1-eta^2);
            dbr  = [-2*xi*(1-eta^2); -2*eta*(1-xi^2)];
            J    = [0.25*[-(1-eta), (1-eta), (1+eta), -(1+eta);
                          -(1-xi), -(1+xi), (1+xi),   (1-xi)]]*xe;
            db   = J \ dbr;                                      % 2 x 1
            if strcmp(type, 'bubble')
                phi  = b;
                dphi = db;
            else                                                 % {b N1, ..., b N4}
                phi  = b*N;
                dphi = db*N + b*dNdx;
            end
        end

        function B = strainMatrix(~, phi, dphi)
            % Rows [eps_xx, eps_yy, sqrt(2) eps_xy] so that B'B gives eps:eps
            % Columns: (mode k, comp x), (mode k, comp y), interleaved
            m = numel(phi);
            B = zeros(3, 2*m);
            for k = 1:m
                B(:,2*k-1) = [dphi(1,k); 0;          dphi(2,k)/sqrt(2)];
                B(:,2*k)   = [0;          dphi(2,k); dphi(1,k)/sqrt(2)];
            end
        end

        function [xi, eta, w] = gaussSquare(~, n)
            k  = 1:n-1;
            be = k./sqrt(4*k.^2 - 1);
            [Vg, Dg] = eig(diag(be,1) + diag(be,-1));
            [t, idx] = sort(diag(Dg));
            wt = 2*Vg(1,idx)'.^2;
            [XI, ETA] = meshgrid(t, t);
            [W1, W2]  = meshgrid(wt, wt);
            xi = XI(:); eta = ETA(:); w = W1(:).*W2(:);
        end

        % ------------------------------------------------------------------
        %  Results
        % ------------------------------------------------------------------

        function printResults(obj, type)
            % Clamped square plate, uniform q: w_max = 0.00126532 q a^4 / D
            D    = obj.young.constant*obj.inertia.constant;
            wRef = 0.00126532/D;
            X    = obj.mesh.coord;
            [~, iC] = min(sum((X - 0.5).^2, 2));
            w    = double(obj.wFun.fValues);
            tau  = double(obj.tauFun.fValues);
            % roughness of tau: max |tau_e - mean of its 4 neighbours| (structured mesh)
            nE = size(obj.mesh.connec,1); ne = round(sqrt(nE));
            T1 = reshape(tau(:,1), ne, ne); T2 = reshape(tau(:,2), ne, ne);
            sm = @(T) conv2(T, [0 1 0; 1 0 1; 0 1 0]/4, 'valid');
            r1 = T1(2:end-1,2:end-1) - sm(T1); r2 = T2(2:end-1,2:end-1) - sm(T2);
            fprintf('[%s] roughness of tau = %.3e\n', type, max(abs([r1(:); r2(:)])));
            fprintf('[%s] w(0.5,0.5) = %.6f   reference = %.6f   error = %.2f%%   max|tau| = %.3e\n', ...
                    type, w(iC), wRef, 100*abs(w(iC)-wRef)/wRef, max(abs(tau(:))));
        end

        function plotSpuriousModes(obj, Nker, nModes)
            % Shear (tau) part of the first kernel vectors of the Galerkin matrix
            X  = obj.mesh.coord;
            cn = obj.mesh.connec;
            nTau = length(obj.computeFreeDofs(obj.bcTau));
            iTau = size(Nker,1) - nTau + (1:nTau);
            nModes = min(nModes, size(Nker,2));
            figure('Name', 'Spurious shear modes (Galerkin)', 'Position', [100 100 1300 650])
            for k = 1:nModes
                tau = reshape(Nker(iTau,k), 2, [])';
                for c = 1:2
                    subplot(2, nModes, (c-1)*nModes + k)
                    patch('Faces', cn, 'Vertices', X, 'FaceVertexCData', tau(:,c), ...
                          'FaceColor', 'flat', 'EdgeColor', [0.7 0.7 0.7]);
                    axis equal tight; colorbar
                    if c == 1; title(sprintf('mode %d, \\tau_x', k)); else; title(sprintf('mode %d, \\tau_y', k)); end
                end
            end
        end

        function plotResults(obj, type)
            X   = obj.mesh.coord;
            cn  = obj.mesh.connec;
            w   = double(obj.wFun.fValues);
            tau = double(obj.tauFun.fValues);            % nElem x 2 (P0)

            figure('Name', ['Kirchhoff - ' type], 'Position', [100 100 1300 380])
            subplot(1,3,1)
            patch('Faces', cn, 'Vertices', X, 'FaceVertexCData', w, ...
                  'FaceColor', 'interp', 'EdgeColor', [0.7 0.7 0.7]);
            axis equal tight; colorbar; title(['w - ' type])
            subplot(1,3,2)
            patch('Faces', cn, 'Vertices', X, 'FaceVertexCData', tau(:,1), ...
                  'FaceColor', 'flat', 'EdgeColor', [0.7 0.7 0.7]);
            axis equal tight; colorbar; title(['\tau_x - ' type])
            subplot(1,3,3)
            patch('Faces', cn, 'Vertices', X, 'FaceVertexCData', tau(:,2), ...
                  'FaceColor', 'flat', 'EdgeColor', [0.7 0.7 0.7]);
            axis equal tight; colorbar; title(['\tau_y - ' type])
        end

        % ------------------------------------------------------------------
        %  Boundary conditions and reduction (as in TutorialShellsKirchhoff)
        % ------------------------------------------------------------------

        function createBoundaryConditions(obj)
            obj.bcU = obj.createGeneralBoundaryConditions([1 2]);
            obj.bcT = obj.createGeneralBoundaryConditions([1 2]);
            obj.bcW = obj.createGeneralBoundaryConditions([1]);
            obj.bcTau = obj.createLagrangeMultiplierCondition();
        end

        function bc = createLagrangeMultiplierCondition(obj)
            % all multiplier dofs are free (no dofs removed by hand)
            bc.dirichletFun.nDofs = obj.tauFun.nDofs;
            bc.free_dofs = 1:obj.tauFun.nDofs;
            bc.dirichlet_dofs = [];
            bc.dirichlet_vals = [];
        end

        function bc = createGeneralBoundaryConditions(obj,direct)
            TOL = 1e-12;
            xMax    = max(obj.mesh.coord(:,1));
            yMax    = max(obj.mesh.coord(:,2));
            xMin    = min(obj.mesh.coord(:,1));
            yMin    = min(obj.mesh.coord(:,2));
            isLeft  = @(coor)  abs(coor(:,1)-xMin)< TOL;
            isRight = @(coor)  abs(coor(:,1)-xMax)< TOL;
            isTop   = @(coor)  abs(coor(:,2)-yMax)< TOL;
            isBotom = @(coor)  abs(coor(:,2)-yMin)< TOL;

            sDir{1}.domain    = @(coor) isLeft(coor) | isRight(coor) | isTop(coor) | isBotom(coor);
            sDir{1}.direction = direct;
            sDir{1}.value     = 0;
            sDir{1}.ndim = length(direct);

            dirichletFun = [];
            for i = 1:numel(sDir)
                dir = DirichletCondition(obj.mesh, sDir{i});
                dirichletFun = [dirichletFun, dir];
            end
            s.dirichletFun = dirichletFun;
            s.periodicFun  = [];
            s.pointloadFun = [];
            s.mesh = obj.mesh;
            bc = BoundaryConditions(s);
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
