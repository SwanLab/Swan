classdef TutorialPlateKirchhoffTriVMS < handle
    % Kirchhoff plate on TRIANGLES, mixed form with Lagrange multiplier
    % (same structure as TutorialShellsKirchhoffVMS), following Alex's notes
    % (Section 5, extended to the plate):
    %
    %   L = D/2 ||eps(theta)||^2 - (q,w) - (m,theta) + (tau, grad w - theta)
    %
    %   D (eps(theta), eps(dtheta)) - (tau, dtheta)  = (m, dtheta)
    %                                 (tau, grad dw) = (q, dw)
    %  -(theta, dtau) + (grad w, dtau)               = 0      (theta = grad w)
    %
    %   theta, w : P1 (triangles)     tau (shear force, multiplier) : P0
    %   clamped square plate (w = 0, theta = 0 on the boundary), q = 1, m = 0
    %
    % Residual of the moment equilibrium: R = m + div(D eps(theta)) + tau.
    % With m = 0 and P1 rotations, eps(theta) is constant in each triangle,
    % so div(D eps(theta)) = 0 and R = tau. Alex's stabilizing term is then
    %   -tau_K/2 sum_K ||tau||_K^2   ->   -tau_K (tau, dtau)_K  in the tau-tau block.
    %
    % Cases:
    %   'galerkin' : no stabilization (zero tau-tau block)
    %   'residual' : Alex's term, tau_K = 1/L, L = sup D||eps(eta)||^2/||eta||^2
    %                over the cubic bubble eta = b e_c, b = 27 l1 l2 l3
    %   'bubble'   : exact condensation of the same bubble (static condensation)
    %                (eps(N) is constant and b = 0 on dK, so only tau-tau changes)
    % (To avoid confusion: tau is the shear force, tauStab the parameter.)

    properties (Access = private)
        mesh
        young
        area
        inertia
        uFun
        thetaFun
        wFun
        tauFun
        bcU,bcT,bcW,bcTau
        tauStab
    end

    methods (Access = public)

        function obj = TutorialPlateKirchhoffTriVMS()
            obj.createMesh()
            obj.createMaterialProperties()
            obj.createSolutionField()
            obj.createBoundaryConditions()

            obj.solveCase('galerkin');
            obj.solveCase('residual');
            obj.solveCase('bubble');
        end

    end

    methods (Access = private)

        function createMesh(obj)
            obj.mesh = UnitTriangleMesh(17,17);       % 17 x 17 nodes + cell centres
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
          obj.inertia = ConstantFunction.create(1/12,obj.mesh);
        end

        % ------------------------------------------------------------------
        %  Solve one case
        % ------------------------------------------------------------------

        function solveCase(obj, type)
            LHS = obj.createLHS(type);
            RHS = obj.createRHS();

            Nker = null(full(LHS));
            fprintf('\n[%s] rcond = %.2e  null dim = %d\n', type, rcond(full(LHS)), size(Nker,2));
            if isempty(Nker)
                x = LHS\RHS;
            else
                x0 = pinv(full(LHS))*RHS;            % minimum-norm solution
                % any x0 + Nker*c solves the system: add spurious modes with
                % the amplitude of the shear to make the instability visible
                nTau = length(obj.computeFreeDofs(obj.bcTau));
                iTau = numel(RHS) - nTau + (1:nTau);
                rng(0);
                xk = Nker*randn(size(Nker,2),1);
                x  = x0 + xk*(max(abs(x0(iTau)))/max(abs(xk(iTau))));
                fprintf('[%s] residual: min-norm = %.2e, with spurious modes = %.2e\n', ...
                        type, norm(LHS*x0 - RHS), norm(LHS*x - RHS));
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
        %  LHS: Galerkin blocks + tau-tau block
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
            Ktheta = obj.reduceMatrix(Ktheta,obj.bcT,obj.bcT);

            f = @(u,v) DP(v,u);
            Mthetatau = IntegrateLHS(f,obj.thetaFun,obj.tauFun,obj.mesh,'Domain',2);
            Mthetatau = obj.reduceMatrix(Mthetatau,obj.bcT,obj.bcTau);

            f = @(u,v) DP(u,Grad(v));
            Nwtau = IntegrateLHS(f,obj.wFun,obj.tauFun,obj.mesh,'Domain',2);
            Nwtau = obj.reduceMatrix(Nwtau,obj.bcW,obj.bcTau);

            switch type
                case 'galerkin'
                    Ktautau = sparse(obj.tauFun.nDofs, obj.tauFun.nDofs);
                case 'residual'
                    Ktautau = obj.createResidualTerm();
                case 'bubble'
                    Ktautau = obj.createBubbleCondensation();
            end
            Ktautau = obj.reduceMatrix(Ktautau,obj.bcTau,obj.bcTau);

            nTheta = length(obj.computeFreeDofs(obj.bcT));
            nU     = length(obj.computeFreeDofs(obj.bcU));
            nW     = length(obj.computeFreeDofs(obj.bcW));
            nTau   = length(obj.computeFreeDofs(obj.bcTau));

            Zut     = sparse(nU,nTheta);
            Zuw     = sparse(nU,nW);
            Zutau   = sparse(nU,nTau);
            Zthetaw = sparse(nTheta,nW);
            Zww     = sparse(nW,nW);

            LHS = [Ku     Zut           Zuw       Zutau;
                   Zut'   Ktheta        Zthetaw   -Mthetatau;
                   Zuw'   Zthetaw'      Zww       Nwtau;
                   Zutau' -Mthetatau'   Nwtau'    Ktautau];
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

            % m = 0: the stabilizing term -tau/2 ||m + tau||^2 gives no RHS
            nTau   = length(obj.computeFreeDofs(obj.bcTau));
            RHStau = zeros(nTau,1);

            RHS = [RHSu;RHStheta;RHSw;RHStau];
        end

        % ------------------------------------------------------------------
        %  Stabilization of the tau-tau block
        % ------------------------------------------------------------------

        function [Kff, Mff, Mft, A2] = bubbleBlocks(obj, e)
            % Fine rotations eta = c_x b e_x + c_y b e_y, b = 27 l1 l2 l3
            D  = obj.young.constant*obj.inertia.constant;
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
                wd = A2*w(g);
                Kff = Kff + D*(B'*B)*wd;
                Mff = Mff + b^2*eye(2)*wd;
                Mft = Mft + b*eye(2)*wd;                 % (tau, eta), tau constant
            end
        end

        function Ktautau = createResidualTerm(obj)
            % -tau_K (tau, dtau)_K with tau_K = 1/L, L = max eig(Kff, Mff)
            nElem  = size(obj.mesh.connec,1);
            dofTau = obj.tauFun.getDofConnec();
            vals   = zeros(obj.tauFun.nDofs,1);
            obj.tauStab = zeros(nElem,1);
            for e = 1:nElem
                [Kff, Mff, ~, A2] = obj.bubbleBlocks(e);
                L = max(eig(Kff, Mff));
                obj.tauStab(e) = 1/L;
                vals(dofTau(e,:)) = -obj.tauStab(e)*A2/2;    % -tau |K| per component
            end
            Ktautau = spdiags(vals, 0, obj.tauFun.nDofs, obj.tauFun.nDofs);
        end

        function Ktautau = createBubbleCondensation(obj)
            % -Mft' Kff^-1 Mft per element (exact condensation of the bubble)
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
                obj.tauStab(e) = -trace(Se)/2/(A2/2);        % equivalent tau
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
            fprintf('[%s] w(0.5,0.5) = %.6f   reference = %.6f   error = %.2f%%   max|tau| = %.3e\n', ...
                    type, w(iC), wRef, 100*abs(w(iC)-wRef)/wRef, max(abs(tau(:))));
            if ~strcmp(type, 'galerkin')
                xe = X(obj.mesh.connec(1,:),:);
                h2 = abs(det([ones(3,1), xe]));                   % h^2 = 2 * area
                fprintf('[%s] tauStab*D/h^2 = %.4f  (h^2 = 2*area)\n', type, obj.tauStab(1)*D/h2);
            end
        end

        function plotResults(obj, type)
            X   = obj.mesh.coord;
            cn  = obj.mesh.connec;
            w   = double(obj.wFun.fValues);
            tau = double(obj.tauFun.fValues);            % nElem x 2 (P0)

            figure('Name', ['Kirchhoff tria - ' type], 'Position', [100 100 1300 380])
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
