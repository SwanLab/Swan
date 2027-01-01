%% Parallel code to the classdef ElasticProblem (in src -> Problems -> Elasticity -> ElasticProblem.m)
%% AIM: Solve the problem of non-linear elasticity (/hyperelasticity)

classdef HyperelasticProblem < handle

    properties (Access = public) % new
        uFun
    end

    properties (Access = private)
        mesh
        boundaryConditions
        material
        functional
        tolerance % to rebuild the functional every time the material changes
        maxIter % "..."
        bc % boundary conditions of the last load step
    end

    properties (Access = private)
        monitor
        updater
    end

    methods (Access = public)

        function obj = HyperelasticProblem(cParams)
            obj.init(cParams);
            obj.setMonitoring(cParams);
            obj.setOptimizer(cParams); % generates the DisplacementUpdater that uses N-R
        end

        function updateMaterial(obj, mat) %  og line: ElasticProblem.m
            obj.material = mat; % save new mu and lambda (og line: ElasticProblem.m)

            s.matProp      = mat;
            s.mesh         = obj.mesh;
            s.quadOrder    = 3;
            s.testSpace.u  = LagrangianFunction.create(obj.mesh,obj.mesh.ndim,'P1');
            s.loadBoundary = 2; % the cantilever load is on the right side
            obj.functional = ElasticityFunctional(s);
        
            s.tolerance    = obj.tolerance;
            s.maxIter      = obj.maxIter;
            obj.setOptimizer(s); % Newton uses the new functional
        end

        function u = solve(obj) % diff from ElProbl.m, solves N-R instead of lineal Ku=f
            obj.uFun = LagrangianFunction.create(obj.mesh, obj.mesh.ndim, 'P1'); % modified uFun -> obj.uFun to save the results across the codes
            cost = 0;

            nSteps = length(obj.boundaryConditions.bcValues);
           
            for iStep = 1:nSteps
                [obj.uFun,bc] = obj.preprocess(iStep,nSteps,obj.uFun);
                [obj.uFun,rFun,cost,iterMax] = obj.updater.update(obj.uFun,bc,cost);
                obj.postprocess(iStep,cost,obj.uFun,rFun,iterMax);
            end

            obj.bc  = bc; % save the full load
            u       = obj.uFun;
        end

        function f = computeExternalForces(obj)
            u0 = LagrangianFunction.create(obj.mesh,obj.mesh.ndim,'P1'); % displacement field full of zeros
            f  = -obj.functional.computeGradient(u0,obj.bc); % f = -Fext
        end

        function p = solveAdjoint(obj,f) % new
            free = obj.boundaryConditions.free_dofs;
            K = obj.tangent;
            pVec = zeros(obj.uFun.nDofs,1);
            pVec(free) = -(K(free,free)'\f(free));
            p = LagrangianFunction.create(obj.mesh,obj.mesh.ndim,'P1');
            p.setFValues(reshape(pVec,obj.mesh.ndim,[])');
        end

        function outputData = compute(obj)
            obj.solve();
            outputData = obj.monitor.data;
        end

    end

    methods (Access = private)

        function init(obj,cParams)
            obj.mesh               = cParams.mesh;
            obj.boundaryConditions = cParams.boundaryConditions;
            obj.material           = cParams.material;
            obj.functional         = cParams.functional;
            obj.tolerance = cParams.tolerance;
            obj.maxIter   = cParams.maxIter; 
        end

        function setMonitoring(obj,cParams)
            s.shallDisplay   = cParams.monitoring.set;
            s.shallPrintInfo = cParams.monitoring.printInfo;
            s.shallPrintFile = cParams.monitoring.printFile;
            s.fileNameOut    = cParams.monitoring.fileNameOut;
            obj.monitor = HyperelasticityMonitoring(s);
        end

        function setOptimizer(obj,cParams)

            s.functional = obj.functional;
            s.monitor    = obj.monitor;
            s.tolerance  = cParams.tolerance;
            s.maxIter    = cParams.maxIter;
            obj.updater = DisplacementUpdater(s);
        end

        function [uFun,bc] = preprocess(obj,iStep,nSteps,uFun)
            obj.monitor.printStep(iStep,nSteps)
            bc = obj.boundaryConditions.nextStep();
            uFun.setFValues(obj.updateInitialDisplacement(uFun,bc));
        end

        function u = updateInitialDisplacement(~,uOld,bc)
            restrictedDofs = bc.dirichlet_dofs;
            if isempty(restrictedDofs)
                u = uOld;
            else
                dirich = bc.dirichletFun;
                uVec = reshape(uOld.fValues',[uOld.nDofs 1]);
                dirichVec = reshape(dirich.fValues',[dirich.nDofs 1]);

                uVec(restrictedDofs) = dirichVec(restrictedDofs);
                u = reshape(uVec,[flip(size(uOld.fValues))])';
            end
        end

        function uElas = computeElasticProblem(obj,bc)
            s.mesh = obj.mesh;
            s.scale = 'MACRO';
            s.material = obj.material.tensor;
            s.dim = '2D';
            s.boundaryConditions = bc;
            s.solverType = 'REDUCED';
            s.solverMode = 'DISP';
            s.solverCase = 'DIRECT';
            fem = ElasticProblem(s);
            fem.solve();
            uElas = fem.uFun;
        end

        function [rBC,uBC] = postprocess(obj,iStep,cost,uFun,rFun,iterMax)
            [uBC,rBC] = obj.computeNorm(iStep,uFun,rFun);
            lambdas   = obj.computeStretches(uFun);
            sigma     = obj.computeCauchyStress(uFun);
            obj.printAndSave(iStep,cost(end),uBC,rBC,uFun,rFun,iterMax);
            obj.monitor.printOutput(iStep,uFun,rFun);
        end

        function [uBC,rBC] = computeNorm(obj,step,uFun,rFun)
            UpSide = max(obj.mesh.coord(:,2));
            isInUp = abs(obj.mesh.coord(:,2)-UpSide)< 1e-12;
            nodes = 1:obj.mesh.nnodes;
            if ismember(obj.boundaryConditions.type, ["ForceTractionY", "ForceTractionYClamped"])
                uBC = norm(mean(uFun.fValues(nodes(isInUp),2)));
                rBC = obj.boundaryConditions.bcValues(step);
            elseif ismember(obj.boundaryConditions.type, ["DisplacementTractionY","DisplacementTractionYClamped"])
                rBC = norm(sum(rFun.fValues(nodes(isInUp),2)));
                uBC = obj.boundaryConditions.bcValues(step);
            else
                rBC = Norm(rFun,'L2');
                uBC = Norm(uFun,'L2');
            end
        end

        function lambdas = computeStretches(~,u)
            F = Identity(u) + Grad(u);
            C = F'*F;
            lambdas = (Eigen(C).^0.5);
        end

        function sigma = computeCauchyStress(obj,u)
            mu     = obj.material.mu;
            lambda = obj.material.lambda;
            I = Identity(u);
            F = I + Grad(u);
            b = F*F';
            jac = Det(F);
            sigma = Expand(mu./jac,2).*(b-I) + ...
                    Expand(lambda.*(log(jac))./jac,2).*I;
        end

        function printAndSave(obj,step,energy,uBC,rBC,uFun,rFun,iterMax)
            obj.monitor.updateAndRefresh(step,{[energy;uBC],[],[rBC;uBC],[iterMax]});
            obj.saveData(step,energy,uBC,rBC,uFun,rFun,iterMax);
        end

        function saveData(obj,step,energy,uBC,rBC,uFun,rFun,iterMax)
            s.r    = rBC;
            s.rFun = rFun;
            s.u    = uBC;
            s.uFun = uFun;
            s.energy = energy;
            s.numIter = iterMax;
            obj.monitor.saveData(step,s)
        end

    end

end

