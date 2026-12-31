classdef ModalFunction < BaseFunction

    properties (Access = public)
        %         ndimf
        nbasis
        fValues
        basisFunctions
    end

    properties (GetAccess = public, SetAccess = private)
        nDofs
        nDofsElem
    end

    properties (Access = private)
        basisValues
        functionType
    end


    methods (Access = public)

        function obj = ModalFunction(cParams)
            obj.init(cParams)
            obj.computeBasisFunctions();
        end

        function setFValues(obj,fV)
            obj.fValues = fV;
            obj.fxVOld  = [];
        end

        % function fxV = evaluateBasisFunctions(obj,xGLoc)
        %     for ibasis=1:obj.nbasis
        %         phiI = obj.basisFunctions{ibasis}.evaluate(xGLoc);
        %         fxV{ibasis}=phiI;
        %     end
        % end

        function plot(obj)
            p1DiscFun = obj.project('P1D');
            p1DiscFun.plot();
        end

        function [MF,dofs] = restrictToBoundary(obj,bMesh)
            nodes          = unique(bMesh.globalConnec(:));
            %              s.mesh         = mesh;
            %              s.fValues      = zeros(obj.nbasis,1);
            %              functionType = obj.functionType;
            for i=1:obj.nbasis
                basis{i} = obj.basisFunctions{i}.fValues(nodes,:);
            end
            MF   = ModalFunction.create(bMesh.mesh,basis,obj.functionType);
            MF.setFValues(obj.fValues);
            dofs = 1:obj.nbasis; % Modes are global: the same on every boundary
        end

        function c = getDofConnec(obj) % Modes are global: every element sees all of them
            c = repmat(1:obj.nbasis,[obj.mesh.nelem 1]);
        end

        function phiI = evaluateBasis(obj,iDof,xV)
            phiI = obj.basisFunctions{iDof}.evaluate(xV);
        end

        function gradI = evaluateBasisGrad(obj,iDof,xV) % ndimf x ndim, as in LagrangianFunction
            gradI = pagetranspose(obj.basisFunctions{iDof}.computeGrad(xV));
        end

        function gradF = computeGrad(obj,xV)
            gradF = 0;
            for iBasis = 1:obj.nbasis
                fI    = obj.fValues(iBasis);
                gradI = Grad(obj.basisFunctions{iBasis}).evaluate(xV);
                gradF = gradF + fI*gradI;
            end
        end



        
    end

    methods (Access = public, Static)

        function MF = create(mesh,basis,functionType)
            nbasis         = numel(basis);
            s.fValues      = zeros(nbasis,1);
            s.mesh         = mesh;
            s.basis        = basis;
            if size(functionType,2) == 1
                ftype          = repmat(functionType, 1, nbasis);
                s.functionType = ftype;
            else
                s.functionType = functionType;
            end            
            MF = ModalFunction(s);
        end

        function MF = createFromFunctions(functions)
            mesh         = functions{1}.mesh;
            basis        = {};
            functionType = {};
            fValues      = [];
            for iFun = 1:numel(functions)
                fun = functions{iFun};
                for iBasis = 1:fun.nbasis
                    phi = fun.basisFunctions{iBasis};
                    if ~isa(phi,'LagrangianFunction')
                        phi = phi.project('P1');
                    end
                    basis{end+1}        = phi.fValues;
                    functionType{end+1} = phi.order;
                end
                fValues = [fValues; fun.fValues(:)];
            end
            MF = ModalFunction.create(mesh,basis,functionType);
            MF.setFValues(fValues);
        end

        function fS = times(f1,f2)
            fS = f1.fValues.*f2.fValues;
            s.fValues = fS;
            s.mesh    = f1.mesh;
            fS = ModalFunction(s);
        end

        function fS = sum(f1,f2)
            fS = f1.fValues+f2.fValues;
            s.fValues = fS;
            s.mesh    = f1.mesh;
            fS = ModalFunction(s);
        end

    end

    methods (Access = private)

        function init(obj,cParams)
            obj.mesh         = cParams.mesh;
            obj.ndimf        = obj.mesh.ndim;
            obj.fValues      = cParams.fValues;
            obj.basisValues  = cParams.basis;
            obj.functionType = cParams.functionType;
            obj.nbasis       = numel(cParams.basis);
            obj.nDofs        = obj.nbasis;
            obj.nDofsElem    = obj.nbasis;
        end

        %         function fvalue = dof2nodesFields(obj,basis)
        %             nmodes = size(basis,2);
        %             ndimf  = obj.ndimf;
        %             nnode  = obj.mesh.nnodes;
        %             %             for idimf=1:ndimf
        %             % %                 aux=reshape(basis(idimf:ndimf:end,:),[nnode nmodes]);
        %             %                aux=basis(idimf:ndimf:end,:);
        %             %                fvalue(:,:,idimf)=aux;
        %             %             end
        %
        %             for imode=1:nmodes
        %                 for idimf=1:ndimf
        %                     fvalue(:,idimf,imode)=basis(idimf:ndimf:end,imode);
        %                 end
        %             end
        %         end


        function computeBasisFunctions(obj)
            s.mesh  = obj.mesh;
            for ibasis=1:obj.nbasis
                s.fValues      = obj.basisValues{ibasis};
                s.order = obj.functionType{ibasis};
                obj.basisFunctions{ibasis} = LagrangianFunction(s);
                %                obj.basisFunctions{ibasis} = FunctionFactory.create(s);
                %                obj.basisFunctions{ibasis} = P1Function(s);
                %                obj.basisFunctions{ibasis}.plot
            end
        end

    end

    methods(Access = protected)

        function fxV = evaluateNew(obj, xGLoc)
            nelem=obj.mesh.nelem;
            sizeaux= [obj.ndimf,size(xGLoc,2),nelem];
            fxV = zeros(sizeaux);
            for ibasis = 1:obj.nbasis
                fI   = obj.fValues(ibasis);
                phiI = obj.basisFunctions{ibasis}.evaluate(xGLoc);
                fxV = fxV + phiI*fI;
            end
        end

    end

end