classdef TutorialBeamEulerBernoulliVMS < handle
    % Euler-Bernoulli beam, mixed form with Lagrange multiplier (same
    % structure as TutorialShellsKirchhoffVMS), following Alex's notes
    % "VMS stabilization of Stokes as one MM step", Section 5:
    %
    %   L(w,theta,Q) = EI/2 |theta'|^2 - (q,w) - (m,theta) + (Q, w' - theta)
    %
    %   EI (theta', dtheta') - (Q, dtheta) = (m, dtheta)
    %                          (Q, dw')    = (q, dw)
    %  -(theta, dQ) + (w', dQ)             = 0          (theta = w')
    %
    %   w, theta : P1      Q (shear force, multiplier) : P0
    %   beam clamped at both ends (w = theta = 0), uniform q, m = 0
    %
    % Cases:
    %   'galerkin' : no stabilization (zero Q-Q block)
    %   'residual' : Alex's term  -tau/2 sum_K ||m + EI theta'' + Q||_K^2
    %                With m = 0 and P1 rotations (theta'' = 0 in K) it is
    %                -tau/2 sum_K ||Q||_K^2, i.e.  -tau (Q, dQ)_K  in the Q-Q block.
    %                tau = 1/L, L = EI ||b'||^2 / ||b||^2 for the bubble b
    %                (P2 bubble: tau = h^2/(10 EI))
    %   'bubble'   : exact condensation of the same bubble (static condensation),
    %                i.e. -tau ||P' Q||^2 with P' the projection on the bubble
    %                (equivalent tau = h^2/(12 EI) for the P2 bubble)
    %
    % Exact solution (clamped-clamped, uniform q, length 1):
    %   w = q x^2 (1-x)^2 / (24 EI),  theta = w',  Q = q (1/2 - x)

    properties (Access = private)
        mesh
        young
        inertia
        load
        moment
        thetaFun
        wFun
        Qvalues                      % P0 shear force, one value per element
        bcT,bcW
        tauStab
    end

    methods (Access = public)

        function obj = TutorialBeamEulerBernoulliVMS()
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
            nElem = 16;
            s.coord  = linspace(0, 1, nElem+1)';
            s.connec = [(1:nElem)', (2:nElem+1)'];
            obj.mesh = Mesh.create(s);
        end

        function createMaterialProperties(obj)
            obj.young   = ConstantFunction.create(1,obj.mesh);
            obj.inertia = ConstantFunction.create(1/12,obj.mesh);
            obj.load    = 1;                          % q
            obj.moment  = 0;                          % m
        end

        function createSolutionField(obj)
            obj.thetaFun = LagrangianFunction.create(obj.mesh,1,'P1');
            obj.wFun     = LagrangianFunction.create(obj.mesh,1,'P1');
            obj.Qvalues  = zeros(size(obj.mesh.connec,1),1);
        end

        % ------------------------------------------------------------------
        %  Solve one case
        % ------------------------------------------------------------------

        function solveCase(obj, type)
            LHS = obj.createLHS(type);
            RHS = obj.createRHS(type);

            Nker = null(full(LHS));
            fprintf('\n[%s] rcond = %.2e  null dim = %d\n', type, rcond(full(LHS)), size(Nker,2));
            if isempty(Nker)
                x = LHS\RHS;
            else
                x = pinv(full(LHS))*RHS;               % singular: minimum-norm solution
            end

            nTheta = length(obj.computeFreeDofs(obj.bcT));
            nW     = length(obj.computeFreeDofs(obj.bcW));
            nQ     = size(obj.mesh.connec,1);

            tF   = x(1:nTheta,1);
            wF   = x((nTheta+1):(nTheta+nW),1);
            QF   = x((nTheta+nW+1):(nTheta+nW+nQ),1);

            dofFT = obj.computeFreeDofs(obj.bcT);
            dofFW = obj.computeFreeDofs(obj.bcW);

            thetaT = zeros(obj.thetaFun.nDofs,1);
            thetaT(dofFT,1) = tF;
            obj.thetaFun.setFValues(thetaT);

            wT = zeros(obj.wFun.nDofs,1);
            wT(dofFW,1) = wF;
            obj.wFun.setFValues(wT);

            obj.Qvalues = QF;

            obj.printResults(type);
            obj.plotResults(type);
        end

        % ------------------------------------------------------------------
        %  LHS: Galerkin blocks + stabilization of the Q-Q block
        % ------------------------------------------------------------------

        function LHS = createLHS(obj, type)
            E = obj.young;
            I = obj.inertia;
            f = @(u,v) E.*I.*DP(Grad(v),Grad(u));
            Ktheta = IntegrateLHS(f,obj.thetaFun,obj.thetaFun,obj.mesh,'Domain',2);

            [MthetaQ, NwQ, MQQ] = obj.createMultiplierBlocks();

            switch type
                case 'galerkin'
                    KQQ = sparse(size(MQQ,1), size(MQQ,2));
                case 'residual'
                    obj.computeTau('residual');
                    KQQ = -spdiags(obj.tauStab,0,numel(obj.tauStab),numel(obj.tauStab))*MQQ;
                case 'bubble'
                    KQQ = obj.createBubbleCondensation();
            end

            Ktheta  = obj.reduceMatrix(Ktheta,obj.bcT,obj.bcT);
            MthetaQ = MthetaQ(obj.computeFreeDofs(obj.bcT),:);
            NwQ     = NwQ(obj.computeFreeDofs(obj.bcW),:);

            nTheta = length(obj.computeFreeDofs(obj.bcT));
            nW     = length(obj.computeFreeDofs(obj.bcW));
            Zthetaw = sparse(nTheta,nW);
            Zww     = sparse(nW,nW);

            LHS = [Ktheta     Zthetaw   -MthetaQ;
                   Zthetaw'   Zww       NwQ;
                   -MthetaQ'  NwQ'      KQQ];
        end

        function [MthetaQ, NwQ, MQQ] = createMultiplierBlocks(obj)
            % Q is P0 (one value per element). Swan's P0 on lines is not
            % usable, so these blocks are assembled element by element:
            %   MthetaQ = (Q, dtheta) : int_K N_i dx = h/2
            %   NwQ     = (Q, dw')    : int_K N_i' dx = -1, +1
            %   MQQ     = (Q, dQ)     : h (P0 mass matrix)
            x  = obj.mesh.coord(:,1);
            cn = obj.mesh.connec;
            nE = size(cn,1);
            nN = obj.mesh.nnodes;
            h  = x(cn(:,2)) - x(cn(:,1));
            I  = [cn(:,1); cn(:,2)];
            J  = [(1:nE)'; (1:nE)'];
            MthetaQ = sparse(I, J, [h/2; h/2],                nN, nE);
            NwQ     = sparse(I, J, [-ones(nE,1); ones(nE,1)], nN, nE);
            MQQ     = spdiags(h, 0, nE, nE);
        end

        function RHS = createRHS(obj, type)
            q = ConstantFunction.create(obj.load,obj.mesh);
            m = ConstantFunction.create(obj.moment,obj.mesh);

            ftheta   = @(v) m.*v;
            RHStheta = IntegrateRHS(ftheta,obj.thetaFun,obj.mesh,'Domain',2);
            RHStheta = obj.reduceVector(RHStheta,obj.bcT);

            fw = @(v) q.*v;
            RHSw = IntegrateRHS(fw,obj.wFun,obj.mesh,'Domain',2);
            RHSw = obj.reduceVector(RHSw,obj.bcW);

            % Q row: from -tau/2 ||m + Q||^2 the term -tau (m, dQ) goes to the RHS
            x  = obj.mesh.coord(:,1);
            cn = obj.mesh.connec;
            h  = x(cn(:,2)) - x(cn(:,1));
            RHSQ = zeros(size(cn,1),1);
            if strcmp(type, 'residual')
                RHSQ = obj.tauStab.*(obj.moment*h);
            end
            % ('bubble' with m = 0 has no extra load either)

            RHS = [RHStheta;RHSw;RHSQ];
        end

        % ------------------------------------------------------------------
        %  tau = 1/L from the bubble, and exact bubble condensation
        % ------------------------------------------------------------------

        function computeTau(obj, ~)
            % L = EI ||b'||^2 / ||b||^2 for the P2 bubble b = 4 xi (1 - xi)
            % (one bubble per element: mu = L, so tau = 1/L is exact)
            EI = obj.young.constant*obj.inertia.constant;
            x  = obj.mesh.coord(:,1);
            cn = obj.mesh.connec;
            nE = size(cn,1);
            [xi, w] = obj.gauss01(5);
            b  = 4*xi.*(1-xi);
            obj.tauStab = zeros(nE,1);
            for e = 1:nE
                h  = x(cn(e,2)) - x(cn(e,1));
                db = 4*(1-2*xi)/h;
                L  = EI*h*sum(w.*db.^2) / (h*sum(w.*b.^2));
                obj.tauStab(e) = 1/L;                  % = h^2/(10 EI)
            end
        end

        function KQQ = createBubbleCondensation(obj)
            % Fine rotation eta = c b in each element. With P1 theta,
            % EI (theta', b') = 0, so only the Q-Q block changes:
            %   KQQ = - (int b)^2 / (EI int b'^2)   per element
            EI = obj.young.constant*obj.inertia.constant;
            x  = obj.mesh.coord(:,1);
            cn = obj.mesh.connec;
            nE = size(cn,1);
            [xi, w] = obj.gauss01(5);
            b  = 4*xi.*(1-xi);
            d  = zeros(nE,1);
            obj.tauStab = zeros(nE,1);
            for e = 1:nE
                h   = x(cn(e,2)) - x(cn(e,1));
                db  = 4*(1-2*xi)/h;
                Kff = EI*h*sum(w.*db.^2);
                Mft = h*sum(w.*b);                     % (Q, eta), Q constant
                d(e) = -Mft^2/Kff;
                obj.tauStab(e) = -d(e)/h;              % equivalent tau = h^2/(12 EI)
            end
            KQQ = spdiags(d, 0, nE, nE);
        end

        function [xi, w] = gauss01(~, n)
            k  = 1:n-1;
            be = k./sqrt(4*k.^2 - 1);
            [Vg, Dg] = eig(diag(be,1) + diag(be,-1));
            [t, idx] = sort(diag(Dg));
            xi = (t + 1)/2;
            w  = Vg(1,idx)'.^2;                        % sums to 1 on [0,1]
        end

        % ------------------------------------------------------------------
        %  Results
        % ------------------------------------------------------------------

        function printResults(obj, type)
            EI = obj.young.constant*obj.inertia.constant;
            q  = obj.load;
            x  = obj.mesh.coord(:,1);
            cn = obj.mesh.connec;
            xc = mean(x(cn),2);
            w  = double(obj.wFun.fValues);
            th = double(obj.thetaFun.fValues);
            Q  = obj.Qvalues;

            wEx  = q*x.^2.*(1-x).^2/(24*EI);
            thEx = q*x.*(1-x).*(1-2*x)/(12*EI);
            QEx  = q*(0.5 - xc);

            [~, iC] = min(abs(x - 0.5));
            fprintf('[%s] w(0.5) = %.6f   exact = %.6f   error = %.2f%%\n', ...
                    type, w(iC), wEx(iC), 100*abs(w(iC)-wEx(iC))/wEx(iC));
            fprintf('[%s] max|w - w_ex| = %.3e   max|theta - theta_ex| = %.3e   max|Q - Q_ex(xc)| = %.3e\n', ...
                    type, max(abs(w-wEx)), max(abs(th-thEx)), max(abs(Q-QEx)));
            if ~strcmp(type, 'galerkin')
                h = x(cn(1,2)) - x(cn(1,1));
                fprintf('[%s] tau*EI/h^2 = %.4f\n', type, obj.tauStab(1)*EI/h^2);
            end
        end

        function plotResults(obj, type)
            EI = obj.young.constant*obj.inertia.constant;
            q  = obj.load;
            x  = obj.mesh.coord(:,1);
            cn = obj.mesh.connec;
            xe = linspace(0,1,400)';

            figure('Name', ['Beam - ' type], 'Position', [100 100 1300 380])
            subplot(1,3,1)
            plot(xe, q*xe.^2.*(1-xe).^2/(24*EI), 'k-', 'LineWidth', 1.5); hold on
            plot(x, double(obj.wFun.fValues), 'o-'); grid on
            xlabel('x'); title(['w - ' type]); legend('exact', 'FE', 'Location', 'south')

            subplot(1,3,2)
            plot(xe, q*xe.*(1-xe).*(1-2*xe)/(12*EI), 'k-', 'LineWidth', 1.5); hold on
            plot(x, double(obj.thetaFun.fValues), 'o-'); grid on
            xlabel('x'); title(['\theta - ' type]); legend('exact', 'FE', 'Location', 'south')

            subplot(1,3,3)
            plot(xe, q*(0.5 - xe), 'k-', 'LineWidth', 1.5); hold on
            xs = reshape([x(cn(:,1))'; x(cn(:,2))'], [], 1);
            Qs = reshape([obj.Qvalues'; obj.Qvalues'], [], 1);
            plot(xs, Qs, '-'); grid on
            xlabel('x'); title(['Q - ' type]); legend('exact', 'FE (P0)', 'Location', 'northeast')
        end

        % ------------------------------------------------------------------
        %  Boundary conditions and reduction (as in the plate tutorial)
        % ------------------------------------------------------------------

        function createBoundaryConditions(obj)
            obj.bcT = obj.createGeneralBoundaryConditions([1]);
            obj.bcW = obj.createGeneralBoundaryConditions([1]);
        end

        function bc = createGeneralBoundaryConditions(obj,direct)
            TOL = 1e-12;
            xMax    = max(obj.mesh.coord(:,1));
            xMin    = min(obj.mesh.coord(:,1));
            isLeft  = @(coor)  abs(coor(:,1)-xMin)< TOL;
            isRight = @(coor)  abs(coor(:,1)-xMax)< TOL;

            sDir{1}.domain    = @(coor) isLeft(coor) | isRight(coor);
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
