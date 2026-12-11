classdef FilterPDEChambollePockContinue < handle

    properties (Access = private)
        epsilon
        thetaRel
        tauG
        tauF
        eta
        k
        mesh
        proxF
        proxG
        filterLump
        rho0
        sigma0
        rhoExact
        CGlobal
        alpha
        beta
        delta
        aDrop
        smooth
        tol
        MassRho
        MassSigma
        StiffRho
        solverDiv
        MassLump
        Bt
        B
        linSolver
        linTol
        wDiv
        wProx
        solverProxG
        metric
    end

    properties (GetAccess = public, SetAccess = private)
        nIterPCG
        nIterCP
    end

    methods (Access = public)

        function obj = FilterPDEChambollePockContinue(cParams)
            obj.init(cParams);
            %obj.createFilter();
            obj.createProximals();
            obj.rho0   = LagrangianFunction.create(obj.mesh, 1, 'P1');
            obj.sigma0 = LagrangianFunction.create(obj.mesh, 2, 'P0');
        end
    
        function rho = compute(obj,chi,quadType)
         %   obj.rhoExact = obj.computeExactSolution(chi);
            proxG = @(rhoV) obj.proxG(rhoV,chi.fValues);
            [uV,zV] = obj.solveWithChambollePockAlgorithm(obj.rho0.fValues,obj.sigma0.fValues,obj.proxF,proxG,obj.tauF,obj.tauG,obj.thetaRel);
            rho = LagrangianFunction.create(obj.mesh,1,'P1');   rho.setFValues(uV);
            sigma = LagrangianFunction.create(obj.mesh,2,'P0'); sigma.setFValues(zV);
            obj.rho0 = rho;
            obj.sigma0 = sigma;
        end        

        function obj = updateEpsilon(obj,epsilon)
            if obj.hasEpsilonChanged(epsilon)
                obj.epsilon = epsilon;
            end 
        end

    end

    methods (Access = private)

        function init(obj,cParams)
           obj.mesh = cParams.mesh;
           obj.thetaRel = 1;
           h = obj.mesh.computeMeanCellSize();
           obj.epsilon  = 0.1;%(4*h)^2;
           obj.tauF = 0.1*h;% obj.epsilon; 
           obj.tauG = 0.1*h;% obj.epsilon;  
           obj.eta = 0;%obj.epsilon; %0
           obj.k = [1 1]';
           obj.k = obj.k/norm(obj.k);
           obj.alpha = 1;
           obj.beta  = obj.epsilon;0.001;
           obj.tol   = 0.001;%99;%1e0;
           u = 85;
           gamma = 90;
           CAnisotropic = [tand(u),0;0,1/tand(u)];
           R = [cosd(gamma),-sind(gamma)
               sind(gamma), cosd(gamma)];
           obj.CGlobal = R*CAnisotropic*R';
           obj.metric = 'Segment';
           if isfield(cParams,'metric')
               obj.metric = cParams.metric;
           end
           if strcmp(obj.metric,'Isotropic')
               obj.CGlobal = eye(2);
           end
           if strcmp(obj.metric,'Ellipse')
               obj.CGlobal = cParams.A;
           end
           % segment anisotropy: psi^2 = alpha^2 (xi.k)_+^2 + beta^2 (xi.k)_-^2 + delta^2 |xi|^2
           obj.delta = 0;
           if isfield(cParams,'alpha'), obj.alpha = cParams.alpha; end
           if isfield(cParams,'beta'),  obj.beta  = cParams.beta;  end
           if isfield(cParams,'delta'), obj.delta = cParams.delta; end
           if isfield(cParams,'k'),     obj.k = cParams.k(:)/norm(cParams.k); end
           % droplet anisotropy: phi(xi) = max(|xi|, a xi.k), W = conv(B_1 U {a k})
           obj.aDrop = 2;
           if isfield(cParams,'a'),     obj.aDrop = cParams.a; end
           % smoothing c = smooth: F = eps(1+c)/2 phi^2 replaced by its Moreau envelope of parameter
           % mu = c/(eps(1+c)), i.e. F* + mu/2|sigma|^2 (strongly convex). The round part stays eps/2|xi|^2,
           % only the kink is smoothed: W becomes W_c = {phi°^2 + c|sigma|^2 <= 1+c} (rounded tip)
           obj.smooth = 0;
           if isfield(cParams,'smooth'), obj.smooth = cParams.smooth; end
           if isfield(cParams,'tol')
               obj.tol = cParams.tol;
           end
           if isfield(cParams,'epsilon')
               obj.epsilon = cParams.epsilon;
           end
           % metric of U: ||u||^2 + eta^2 ||grad u||^2. With eta > 0, ||K|| <= 1/eta on any mesh,
           % so tauF*tauG < eta^2 gives mesh-independent steps (eta = 0: tau ~ h)
           if isfield(cParams,'eta')
               obj.eta = cParams.eta;
           end
           if obj.eta > 0
               obj.tauF = 0.95*obj.eta;
               obj.tauG = 0.95*obj.eta;
           end
           if isfield(cParams,'tau')
               obj.tauF = cParams.tau;
               obj.tauG = cParams.tau;
           end
           rhoN = LagrangianFunction.create(obj.mesh,1,'P1');
           obj.MassRho  = IntegrateLHS(@(u,v) DP(v,u),rhoN,rhoN,obj.mesh,'Domain');
           obj.StiffRho = IntegrateLHS(@(u,v) DP(Grad(v),Grad(u)),rhoN,rhoN,obj.mesh,'Domain');
           obj.MassLump = full(sum(obj.MassRho,2));
           [obj.Bt,obj.B] = obj.assembleDivergence();
           M = obj.MassRho; K = obj.StiffRho; e2 = obj.eta^2;
           % eta > 0: the two Helmholtz systems by Cholesky factorized once ('chol') or by PCG with a
           % smoothed-aggregation AMG V-cycle, warm-started ('amg')
           obj.linSolver = 'chol'; obj.linTol = 1e-8;
           if isfield(cParams,'linSolver'), obj.linSolver = cParams.linSolver; end
           if isfield(cParams,'linTol'),    obj.linTol    = cParams.linTol;    end
           obj.wDiv = zeros(size(M,1),1); obj.wProx = zeros(size(M,1),1); obj.nIterPCG = 0;
           if obj.eta > 0 && strcmp(obj.linSolver,'amg')
               obj.solverDiv   = AggregationAMG(M + e2*K);
               obj.solverProxG = AggregationAMG((1+obj.tauG/obj.epsilon)*M + e2*K);
           elseif obj.eta > 0
               obj.solverDiv   = decomposition(M + e2*K,'chol');
               obj.solverProxG = decomposition((1+obj.tauG/obj.epsilon)*M + e2*K,'chol');
           else
               % explicit CP: U with the lumped L2 metric, K* = ML^{-1} Bt (diagonal), prox_G nodal.
               % ||K||^2 = lambda_max(ML^{-1} K) ~ 1/h^2, by power iteration; tau = 0.95/||K||
               normK = obj.estimateNormK();
               if ~isfield(cParams,'tau')
                   obj.tauF = 0.95/normK; obj.tauG = 0.95/normK;
               end
           end
        end

        function rho = computeExactSolution(obj,chi)
            % A       =  ConstantFunction.create(obj.CGlobal,obj.mesh);
            % s.A     = A;
            % s.trial = LagrangianFunction.create(obj.mesh,1,'P1');
            % s.mesh = obj.mesh;
            % s.filterType = 'PDE';
            % s.boundaryType = 'Neumann';
            % s.metric = 'Anisotropy';
            % f = Filter.create(s);


            s.alpha = obj.alpha;
            s.beta  = obj.beta;
            s.mesh  = obj.mesh;
            s.theta = obj.k;
            s.filterType = 'Segment';
            s.tol0  = obj.tol;
            f = Filter.create(s);


            %s.filterType = 'PDE';
            %s.mesh       = obj.mesh;
            %s.trial      = LagrangianFunction.create(obj.mesh,1,'P1');
            %f            = Filter.create(s);
            f.updateEpsilon(obj.epsilon);
            rho = f.compute(chi,2);        
        end

        function createFilter(obj)
            s.trial = LagrangianFunction.create(obj.mesh,1,'P1');
            s.mesh  = obj.mesh;
            obj.filterLump = FilterLump(s);
        end        

        function  createProximals(obj)
            %proxF = @(z)  proximalDroplet(z,tauF,k,alpha,ep);
            epsF    = obj.epsilon;%;1; 
            switch obj.metric
                case {'Isotropic','Ellipse'}
                    obj.proxF = @(z)  obj.proxEllipse(z,obj.tauF,epsF);
                case 'Droplet'
                    obj.proxF = @(z)  obj.proxDroplet(z,obj.tauF,epsF);
                otherwise
                    obj.proxF = @(z)  obj.proxSegment(z,obj.tauF,epsF);
            end
            tauGEps   = obj.tauG;%/obj.epsilon^2;
            obj.proxG = @(rho,chi) obj.proximalL2Distance(rho,chi,tauGEps);
        end          

        function [u,z] = solveWithChambollePockAlgorithm(obj,u,z,proxF,proxG,tauF,tauG,thetaRel)
            % arrays: u nodal (P1), z = [zx zy] per element (P0); K u = grad u = B u, K* z = (M_U)^{-1} Bt z
            uN = u;
            stopCrit = 1;
            iter = 0;
            while stopCrit > obj.tol
                z    = proxF(z + tauF*reshape(obj.B*uN,[],2));
                uOld = u;
                u    = proxG(u - tauG*obj.applyKadjoint(z));
                uN   = u + thetaRel*(u - uOld);
                stopCrit = obj.normU(u-uOld)/(obj.normU(uOld)+1e-5);
                iter = iter+1;
            end
            obj.nIterCP = iter;
        end

        function w = applyKadjoint(obj,z)
            % K* z: (M + eta^2 K) w = int grad(v).z (lumped M if eta = 0, then explicit)
            F = obj.Bt*z(:);
            if obj.eta > 0
                w = obj.linearSolve(obj.solverDiv,F,'wDiv');
            else
                w = F./obj.MassLump;
            end
        end

      function s = proxEllipse(obj,z,tau,eps)
            % prox of F*(sigma) = 1/(2 eps) sigma.A^{-1}.sigma: sigma = (tau/eps A^{-1} + I)^{-1} z,
            % pointwise after the L2 projection of z onto P0 (A is constant)
            P = (tau/eps*inv(obj.CGlobal) + eye(2))\eye(2);    % 2x2, constant
            s = z*P';
      end

      function s = proxSegment(obj,z,tau,eps)
            % prox of F*, F = eps/2 psi^2, psi^2 = alpha^2 (xi.k)_+^2 + beta^2 (xi.k)_-^2 + delta^2 |xi|^2.
            % Pointwise: the k-component is scaled by 1/(1+tau/(eps*(gamma^2+delta^2))), gamma = alpha or
            % beta by its sign, the orthogonal one by 1/(1+tau/(eps*delta^2)) (0 if delta = 0).
            a = obj.alpha; b = obj.beta; d = obj.delta; k = obj.k;
            ra = 1/(tau/(eps*(a^2+d^2))+1);
            rb = 1/(tau/(eps*(b^2+d^2))+1);
            rp = 0;
            if d > 0, rp = 1/(tau/(eps*d^2)+1); end
            zk = z*k;
            s  = (ra*max(0,zk) + rb*min(0,zk))*k' + rp*(z - zk*k');
      end

      function s = proxDroplet(obj,z,tau,eps)
            % prox of F*, F = eps/2 phi^2, phi(xi) = max(|xi|, a xi.k), by Moreau:
            % sigma = z - tau*x, x = argmin lam/2 phi(x)^2 + 1/2|x-y|^2, y = z/tau, lam = eps/tau.
            % Candidates: |xi| active, a xi.k active, and the two kink rays at angle +-gamma = acos(1/a)
            % from k; the minimizer is the candidate with the lowest objective.
            % with smoothing, prox_{tau(F* + mu/2|.|^2)}(z) = prox_{tau' F*}(z/(1+tau mu)), tau' = tau/(1+tau mu)
            c = obj.smooth; eps = eps*(1+c); mu = c/eps;
            zV = z/(1+tau*mu); tau = tau/(1+tau*mu);
            a = obj.aDrop; k = obj.k; lam = eps/tau;
            g = acos(1/a);
            dp = [cos(g) -sin(g); sin(g) cos(g)]*k; dm = [cos(g) sin(g); -sin(g) cos(g)]*k;
            y = zV/tau;
            C = cat(3, y/(1+lam), y - (lam*a^2/(1+lam*a^2))*(y*k)*k', ...
                    max(0,y*dp)/(1+lam)*dp', max(0,y*dm)/(1+lam)*dm');
            phi2 = max(sum(C.^2,2), a^2*max(0,pagemtimes(C,k)).^2);
            f = lam/2*phi2 + 1/2*sum((C-y).^2,2);
            [~,iMin] = min(f,[],3);
            x = zeros(size(y));
            for c = 1:4
                x(iMin==c,:) = C(iMin==c,:,c);
            end
            s = zV - tau*x;
      end

        % function s = proximalDroplet(obj,z,tau,k,alpha,ep)
        %     s1 = z/(1+tau);
        %     zk  = z*k(:);
        %     z2 = sum(z.^2,2);
        %     tA   = tau/(alpha^2*(1+tau));
        %     tB   = sqrt((alpha^2-1)./(z2-zk.^2+ep));
        %     deltaS = tA*(z + (alpha^2-2)*zk.*k.' - tB.*((z2-2*zk.^2).*k.' + zk.*z));
        %     s      = s1 + (alpha*zk - sqrt(z2) > 0).*deltaS;
        % end

      function Af = createTensorFunction(obj,A)
            op = @(xV) obj.evaluate(xV,A);
            Af = DomainFunction.create(op,obj.mesh,2);
        end

        function fV = evaluate(obj,xV,A)
            nGauss = size(xV,2);
            nElem  = obj.mesh.nelem;
            fV = repmat(A,[1 1 nGauss nElem]);
        end
        
        function rhoV = proximalL2Distance(obj,rhoV,chiV,tauG)
            % prox of tauG*G, G = 1/(2 eps)||u - chi||^2, in the metric of U
            e = obj.epsilon;
            if obj.eta > 0
                M = obj.MassRho; K = obj.StiffRho;
                rhs  = (M + obj.eta^2*K)*rhoV + tauG/e*(M*chiV);
                rhoV = obj.linearSolve(obj.solverProxG,rhs,'wProx');
            else
                rhoV = (chiV + e/tauG*rhoV)/(1+e/tauG);        % nodal (lumped)
            end
        end

        function itHas = hasEpsilonChanged(obj,eps)
            var   = abs(eps - obj.epsilon)/eps;
            itHas = var > 1e-15;
        end

        function x = linearSolve(obj,solver,b,warm)
            if strcmp(obj.linSolver,'amg')
                x = solver.solve(b,obj.(warm),obj.linTol);
                obj.(warm) = x;
                obj.nIterPCG = obj.nIterPCG + solver.lastIter;
            else
                x = solver\b;
            end
        end

        function n = normU(obj,v)
            % norm of U: ||v||^2 + eta^2||grad v||^2 (lumped mass if eta = 0)
            if obj.eta > 0
                n = sqrt(v'*((obj.MassRho + obj.eta^2*obj.StiffRho)*v));
            else
                n = sqrt(obj.MassLump'*v.^2);
            end
        end

        function [Bt,B] = assembleDivergence(obj)
            % Bt*[zx; zy] = int grad(v_i).z for P1 v and P0 z (columns: x components, then y);
            % B u = [grad_x u; grad_y u] per element, B = D^{-1} Bt', D = diag(areas)
            c = obj.mesh.connec; x = obj.mesh.coord; ne = size(c,1); N = size(x,1);
            I = zeros(6*ne,1); J = I; V = I;
            for e = 1:ne
                X = x(c(e,:),:);
                G = [ones(3,1) X] \ eye(3); G = G(2:3,:);
                ar = abs(det([X(2,:)-X(1,:); X(3,:)-X(1,:)]))/2;
                r = 6*(e-1)+(1:6);
                I(r) = [c(e,:) c(e,:)]; J(r) = [e e e ne+e ne+e ne+e]; V(r) = ar*[G(1,:) G(2,:)];
            end
            Bt = sparse(I,J,V,N,2*ne);
            ar = obj.elementAreas();
            B  = spdiags(1./[ar; ar],0,2*ne,2*ne)*Bt';
        end

        function ar = elementAreas(obj)
            c = obj.mesh.connec; x = obj.mesh.coord;
            d1 = x(c(:,2),:)-x(c(:,1),:); d2 = x(c(:,3),:)-x(c(:,1),:);
            ar = abs(d1(:,1).*d2(:,2)-d1(:,2).*d2(:,1))/2;
        end

        function L = estimateNormK(obj)
            % sqrt(lambda_max(ML^{-1} K)), K the stiffness = Bt D^{-1} Bt^T: ||grad u||^2 / ||u||^2_lumped
            v = rand(numel(obj.MassLump),1); l = 0;
            for i = 1:200
                w = (obj.StiffRho*v)./obj.MassLump;
                lNew = (v'*obj.StiffRho*v)/(v'*(obj.MassLump.*v));
                v = w/norm(w);
                if abs(lNew-l) < 1e-6*lNew, break; end
                l = lNew;
            end
            L = sqrt(1.02*lNew);
        end

        


    end

end