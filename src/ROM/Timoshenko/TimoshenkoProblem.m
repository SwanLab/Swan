classdef TimoshenkoProblem < handle

    properties (Access = public)

    end

    properties (Access = private)
        mesh
        DirCond
    end

    properties (Access = private)
        meshReference
        LHS
        Kel
        T
        boundaryConditions
        bcApplier
        assembler
        dispFun
        %reactions
    end

    methods (Access = public)

        function obj = TimoshenkoProblem(cParams)
            obj.init(cParams)
            LHS = obj.computeLHS();
            T   = obj.computeTransferOperator();
            obj.LHS = LHS;
            obj.createBoundaryConditions();
            ss.mesh                 = obj.mesh;
            ss.boundaryConditions   = obj.boundaryConditions;
            obj.bcApplier           = BCApplier(ss);
            %obj.reactions           = obj.computeReactions();
        end

        function [u,uCoarse] = apply(obj,r)
            Fcoarse = obj.projectExternalForce(r);
            RHS     = obj.assembleRHSvector(Fcoarse);
            LHSred = obj.bcApplier.fullToReducedMatrixDirichlet(obj.LHS);
            RHSred = obj.bcApplier.fullToReducedVectorDirichlet(RHS);
            uRed = LHSred\RHSred;
            uCoarse = obj.bcApplier.reducedToFullVectorDirichlet(uRed);
            %             obj.plotSolution(uCoarse,obj.mesh,100,1,obj.iter,0)
            u = obj.reconstructSolution(uCoarse);
        end

    end

    methods (Access = private)

        function init(obj,cParams)
            obj.mesh          = cParams.mesh;
            obj.DirCond       = cParams.DirCond;
            %             obj.dispFun = LagrangianFunction.create(obj.mesh, obj.RVE.ndimf,'P1');
            obj.dispFun       = LagrangianFunction.create(obj.mesh, 3,'P1');
            obj.meshReference = cParams.meshReference;
        end

        function LHS = computeLHS(obj)
            G = 1/(2*1.3);
            L = 1;
            obj.Kel = obj.computeKelement(1, G, 1, 1, 5/6, L);
            LHS     = obj.assembleMatrix(obj.Kel,obj.dispFun,obj.dispFun);
        end


        function Ke = computeKelement(obj, E, G, A, I, kappa, L)
            EI = E * I;
            S  = kappa * G * A;
            EA = E * A;

            Ka = (EA/L)*[1 -1; -1 1];

            Kb = (EI / L) * ...
                [ 0,  0,  0,  0;
                0,  1,  0, -1;
                0,  0,  0,  0;
                0, -1,  0,  1 ];

            Ks = S * ...
                [ 1/L,  1/2, -1/L,  1/2;
                1/2,  L/3, -1/2,  L/6;
                -1/L, -1/2,  1/L, -1/2;
                1/2,  L/6, -1/2,  L/3 ];

            % Assemble into the 6x6 local matrix
            Ke = zeros(6,6);
         
            % Axial DOFs: u1 and u2
            Ke([1 4],[1 4]) = Ka;
         
            % Transverse displacement and rotation DOFs
            idx = [2 3 5 6];
            Ke(idx,idx) = Kb + Ks;
            Ke = repmat(Ke,[1,1,obj.mesh.nelem]);
        end

        function T = computeTransferOperator(obj)
            coord = obj.meshReference.coord;
            xmin = min(coord(:,1));  xmax = max(coord(:,1));
            ymin = min(coord(:,2));  ymax = max(coord(:,2));
            Lx   = xmax - xmin;
            xc   = 0.5*(xmin + xmax);
            yc   = 0.5*(ymin + ymax);               

            xi = 2*(coord(:,1) - xc)'/Lx;           % for the fine point compute the parametric coordinate in [-1,1]
            y  = coord(:,2) - yc;
            N  = obj.dispFun.computeShapeFunctions(xi);
            N  = reshape(N,2,[]);
            N1 = N(1,:)';  N2 = N(2,:)';

            nNodes = size(coord,1);
            T  = zeros(2*nNodes,6);
            ix = 1:2:2*nNodes;                      
            iy = 2:2:2*nNodes;                      
            % ux = N1*u1 - y*N1*th1 + N2*u2 - y*N2*th2
            T(ix,1) = N1;   T(ix,3) = -y.*N1;
            T(ix,4) = N2;   T(ix,6) = -y.*N2;
            % uy = N1*w1 + N2*w2
            T(iy,2) = N1;
            T(iy,5) = N2;

            obj.T = T;

        end

        function m = createReferenceCoarseMesh(obj)
        end


        function A = assembleMatrix(obj,Aelem,f1,f2)
            dofsF1 = f1.getDofConnec();
            if isequal(f1, f2)
                dofsF2 = dofsF1;
            else
                dofsF2 = f2.getDofConnec();
            end
            nDofs1     = numel(f1.fValues);
            nDofs2     = numel(f2.fValues);
            ndofsElem1 = size(Aelem, 1);
            ndofsElem2 = size(Aelem, 2);

            [iElem, jElem] = meshgrid(1:ndofsElem1, 1:ndofsElem2);
            iElem = iElem(:);
            jElem = jElem(:);

            dofsI = dofsF1(:, iElem);
            dofsJ = dofsF2(:, jElem);

            rowIdx = dofsI(:);
            colIdx = dofsJ(:);
            Aval   = permute(Aelem,[3 2 1]);
            values = Aval(:);
            A = sparse(rowIdx, colIdx, values, nDofs1, nDofs2);
        end

        function RHS = assembleRHSvector(obj,F)
            Fcoarse = reshape(F,1,obj.dispFun.nDofsElem,[]);
            Fcoarse = squeeze(Fcoarse);
            RHS     = obj.assembleVector(Fcoarse,obj.dispFun);
        end

        function F = assembleVector(obj,Felem, f)
            dofConnec = f.getDofConnec();
            nDofs     = numel(f.fValues);
            rowIdx    = dofConnec(:);
            Felem = Felem';
            F = sparse(rowIdx, 1, Felem(:), nDofs, 1);
        end

        function R = computeReactions(obj)
            bc      = obj.boundaryConditions;
            dirich  = bc.dirichlet_dofs;
            dirichV = bc.dirichlet_vals;
            if ~isempty(dirich)
                R = -obj.LHS(:,dirich)*dirichV;
            else
                R = zeros(sum(obj.dim.ndofs(:)),1);
            end
        end

        function createBoundaryConditions(obj)
            dirichletFun = [];
            for i = 1:numel(obj.DirCond)
                dir = DirichletCondition(obj.mesh, obj.DirCond{i});
                dirichletFun = [dirichletFun, dir];
            end

            s.pointloadFun = [];
            s.dirichletFun = dirichletFun;
            s.periodicFun  = [];
            s.mesh         = obj.mesh;
            bc             = BoundaryConditions(s);
            %             bM = obj.mesh.createBoundaryMesh();

            %             dirichletBc.boundaryId=1;
            %             dirichletBc.dof=[1,2];
            %             dirichletBc.value=[0,0];
            %             %             newmanBc.boundaryId=2;
            %             %             newmanBc.dof=[2];
            %             %             newmanBc.value=[10];
            %             newmanBc= [];
            %
            %             [dirichlet,pointload] = obj.createBc(bM,dirichletBc,newmanBc);
            %             bc.dirichlet=dirichlet;
            %             bc.pointload=pointload;
            obj.boundaryConditions = bc;
        end

        function Fcoarse = projectExternalForce(obj,Ffine)
            Fcoarse = obj.T'*Ffine;
        end

        function u = reconstructSolution(obj,uCoarse)
            nElem = obj.mesh.nelem;
            dofConec = obj.dispFun.getDofConnec();
            u = zeros(size(obj.T,1),nElem);
            for ielem = 1:nElem
                uCelem = uCoarse(dofConec(ielem,:));
                u(:,ielem) =  obj.T*uCelem;
            end
        end

        function plotSolution(obj,x,mesh,row,col,iter,flag)
            if nargin <7
                flag =0;
            end
            %             xFull = bc.reducedToFullVector(x);
            if size(x,2)==1
                s.fValues = reshape(x,2,[])';
            else
                s.fValues = x;
            end
            %

            s.mesh = mesh;
            s.fValues(:,end+1) = 0;
            s.ndimf = 2;
            s.order = obj.dispFun.order;
            xF = LagrangianFunction(s);
            %             xF.plot();
            if flag == 0
                xF.print(['domain',num2str(row),num2str(col),'_',num2str(iter)],'Paraview')
            elseif flag == 1
                xF.print(['DomainResidual',num2str(row),num2str(col),'_',num2str(iter)],'Paraview')
            elseif flag == 2
                xF.print(['Residual',num2str(row),num2str(col),'_',num2str(iter)],'Paraview')
            elseif flag == 3
                xF.print(['domainFine',num2str(row),num2str(col),'_',num2str(iter)],'Paraview')
            elseif flag == 4
                xF.print(['domainNeuman',num2str(row),num2str(col),'_',num2str(iter)],'Paraview')
            end
            fclose('all');
        end


    end

end