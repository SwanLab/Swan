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
        tol
        MassRho
        MassSigma
        StiffRho
        solverDiv
        solverProxG
        metric
    end

    properties (GetAccess = public, SetAccess = private)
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
            proxG = @(rho) obj.proxG(rho,chi);
            [rho,sigma] = obj.solveWithChambollePockAlgorithm(obj.rho0,obj.sigma0,obj.proxF,proxG,obj.tauF,obj.tauG,obj.thetaRel);            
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
           M = obj.MassRho; K = obj.StiffRho; e2 = obj.eta^2;
           obj.solverDiv   = decomposition(M + e2*K,'chol');
           obj.solverProxG = decomposition((1+obj.tauG/obj.epsilon)*M + e2*K,'chol');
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
                    obj.proxF = @(z)  obj.proxEllipse(z,obj.tauF,epsF,obj.mesh);
                case 'Droplet'
                    obj.proxF = @(z)  obj.proxDroplet(z,obj.tauF,epsF,obj.mesh);
                otherwise
                    obj.proxF = @(z)  obj.proxSegment(z,obj.tauF,epsF,obj.mesh);
            end
            tauGEps   = obj.tauG;%/obj.epsilon^2;
            obj.proxG = @(rho,chi) obj.proximalL2Distance(rho,chi,tauGEps);
        end          

        function [u,z] = solveWithChambollePockAlgorithm(obj,u0,z0,proxF,proxG,tauF,tauG,thetaRel)
            u  = u0;
            uN = u0;
            z   = z0;
            stopCrit = 1; 
            iter = 1;
            while stopCrit > obj.tol
                z      = proxF(z + tauF.*Grad(uN));
                uOld   = u;
                divZ   = obj.computeDivergence(z);%Divergence(z)

                uStar = copy(u);
                uStar.setFValues(u.fValues - tauG.*divZ.fValues);
                u      = proxG(uStar);
                
                uN.setFValues(u.fValues + thetaRel.*(u.fValues - uOld.fValues));
                stopCrit = Norm(u-uOld,'H1',obj.eta)/(Norm(uOld,'H1',obj.eta)+1e-5);
                error(iter) = stopCrit;
                iter = iter+1
            end
            obj.nIterCP = iter-1;
           % plot(log10(error))
           % plot(u)
           % plot(obj.rhoExact)
        end

        function rhoN = computeDivergence(obj,z)
            a = obj.eta;            
            m = obj.mesh;
           % rhoN = LagrangianFunction.create(obj.mesh,1,'P1');
          %  M  = IntegrateLHS(@(u,v) DP(v,u),rhoN,rhoN,m,'Domain');
            %K  = IntegrateLHS(@(u,v) (a^2).*DP(Grad(v),Grad(u)),rhoN,rhoN,m,'Domain');
            F = IntegrateRHS(@(v) DP(Grad(v),z),obj.rho0,m,'Domain');
            %LHS = M+K;
            rhoN = copy(obj.rho0);
            rhoV = obj.solverDiv\full(F);
            rhoV = reshape(rhoV,rhoN.ndimf,[])';
            rhoN.setFValues(rhoV);           
        end
        

      function s = proxEllipse(obj,z,tau,eps,m)
            % prox of F*(sigma) = 1/(2 eps) sigma.A^{-1}.sigma: sigma = (tau/eps A^{-1} + I)^{-1} z,
            % pointwise after the L2 projection of z onto P0 (A is constant)
            P = inv(tau/eps*inv(obj.CGlobal) + eye(2));
            z = project(z,'P0');
            s = LagrangianFunction.create(m,2,'P0');
            s.setFValues(z.fValues*P');
      end

      function s = proxSegment(obj,z,tau,eps,m)
            % prox of F*, F = eps/2 psi^2, psi^2 = alpha^2 (xi.k)_+^2 + beta^2 (xi.k)_-^2 + delta^2 |xi|^2.
            % Pointwise: the k-component is scaled by 1/(1+tau/(eps*(gamma^2+delta^2))), gamma = alpha or
            % beta by its sign, the orthogonal one by 1/(1+tau/(eps*delta^2)) (0 if delta = 0).
            a = obj.alpha; b = obj.beta; d = obj.delta; k = obj.k;
            ra = 1/(tau/(eps*(a^2+d^2))+1);
            rb = 1/(tau/(eps*(b^2+d^2))+1);
            rp = 0;
            if d > 0, rp = 1/(tau/(eps*d^2)+1); end
            z  = project(z,'P0');
            zk = z.fValues*k;
            sV = (ra*max(0,zk) + rb*min(0,zk))*k' + rp*(z.fValues - zk*k');
            s = LagrangianFunction.create(m,2,'P0');
            s.setFValues(sV);
      end

      function s = proxDroplet(obj,z,tau,eps,m)
            % prox of F*, F = eps/2 phi^2, phi(xi) = max(|xi|, a xi.k), by Moreau:
            % sigma = z - tau*x, x = argmin lam/2 phi(x)^2 + 1/2|x-y|^2, y = z/tau, lam = eps/tau.
            % Candidates: |xi| active, a xi.k active, and the two kink rays at angle +-gamma = acos(1/a)
            % from k; the minimizer is the candidate with the lowest objective.
            a = obj.aDrop; k = obj.k; lam = eps/tau;
            g = acos(1/a);
            dp = [cos(g) -sin(g); sin(g) cos(g)]*k; dm = [cos(g) sin(g); -sin(g) cos(g)]*k;
            z = project(z,'P0'); y = z.fValues/tau;
            C = cat(3, y/(1+lam), y - (lam*a^2/(1+lam*a^2))*(y*k)*k', ...
                    max(0,y*dp)/(1+lam)*dp', max(0,y*dm)/(1+lam)*dm');
            phi2 = max(sum(C.^2,2), a^2*max(0,pagemtimes(C,k)).^2);
            f = lam/2*phi2 + 1/2*sum((C-y).^2,2);
            [~,iMin] = min(f,[],3);
            x = zeros(size(y));
            for c = 1:4
                x(iMin==c,:) = C(iMin==c,:,c);
            end
            s = LagrangianFunction.create(m,2,'P0');
            s.setFValues(z.fValues - tau*x);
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
        
        function rhoN = proximalL2Distance(obj,rho,chi,tauG)
           % A       =  ConstantFunction.create(obj.CGlobal,obj.mesh);
            e = obj.epsilon;
            % a = obj.eta;
            rhoN = copy(obj.rho0);
            % m    = obj.mesh;            
           
            % M  = IntegrateLHS(@(u,v) (1+e/tauG).*DP(v,u),rhoN,rhoN,m,'Domain');
            % K  = IntegrateLHS(@(u,v) (e*a^2/tauG).*DP(Grad(v),Grad(u)),rhoN,rhoN,m,'Domain');
            % F1 = IntegrateRHS(@(v) DP(v,chi+e/tauG*rho),rhoN,m,'Domain');
            % F2 = IntegrateRHS(@(v) e*a^2/tauG.*DP(Grad(v),Grad(rho)),rhoN,m,'Domain');
            % rhoV = full((K+M)\(F1+F2));
            

            if obj.eta > 0
                M = obj.MassRho; K = obj.StiffRho;
                rhs  = (M + obj.eta^2*K)*rho.fValues + tauG/e*(M*chi.fValues);
                rhoV = obj.solverProxG\rhs;
            else
                rhoV = (chi.fValues+e/tauG*rho.fValues)/(1+e/tauG);
            end
            rhoV = reshape(rhoV,rhoN.ndimf,[])';
            rhoN.setFValues(rhoV);

        end        

        function itHas = hasEpsilonChanged(obj,eps)
            var   = abs(eps - obj.epsilon)/eps;
            itHas = var > 1e-15;
        end        


    end

end