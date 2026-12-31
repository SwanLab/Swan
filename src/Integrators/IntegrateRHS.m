function RHS = IntegrateRHS(f,test,mesh,type,quadOrder)
sample = f(Test(test,1));
switch class(sample)
    case 'UnfittedFunction'
        s.mesh     = sample.unfittedMesh;
        s.quadType = quadOrder;
        int        = RHSIntegratorUnfitted(s);
        RHS        = int.computeUnfitted(f,test);
    case 'UnfittedBoundaryFunction'
        s.mesh     = sample.unfittedMesh;
        s.quadType = quadOrder;
        int        = RHSIntegratorUnfitted(s);
        RHS        = int.computeUnfittedBoundary(f,test);
    otherwise
        if nargin < 5 || isempty(quadOrder)
            quadOrder = 2;
        end
        switch type
            case 'Domain'
                rhs = integrateElementalRHS(f,test,mesh,quadOrder);
                RHS = assembleVector(rhs, test);
            case 'Boundary'
                bMesh         = mesh.createSingleBoundaryMesh();
                [bTest,iGlob] = restrictFunc(test);
                rhsLoc = IntegrateRHS(f,bTest,bMesh,'Domain',quadOrder);
                [iLoc,~,vals] = find(rhsLoc);
                RHS = sparse(iGlob(iLoc),1,vals, test.nDofs,1);
        end
end
end

function rhs = integrateElementalRHS(f,test,mesh,quadOrder)
quad = Quadrature.create(mesh,quadOrder);
xV = quad.posgp;
w  = quad.weigp;
rhs  = zeros(test.nDofsElem,test.mesh.nelem);
detJ = DetJacobian(mesh);
v = @(i) Test(test,i);
for i = 1:test.nDofsElem
    int = (f(v(i)).*detJ)*w';
    rhs(i,:) = rhs(i,:) + squeezeParticular(int.evaluate(xV),2);
end
end

function F = assembleVector(Felem, f)
dofConnec = f.getDofConnec();
nDofs     = numel(f.fValues);
rowIdx    = dofConnec(:);
Felem = Felem';
F = sparse(rowIdx, 1, Felem(:), nDofs, 1);
end

function [bFunc, dofs] = restrictFunc(func)
    if func.mesh.kFace == 0
        [bFunc, dofs] = func.restrictToBoundary();
    else % Already defined on the boundary
        bFunc = func;
        dofs  = 1:func.nDofs;
    end
end