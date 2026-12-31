function LHS = IntegrateLHS(f,test,trial,mesh,type,quadOrder)
    if nargin < 6 || isempty(quadOrder)
        qTe = test.getOrderNum();
        qTr = trial.getOrderNum();
        quadOrder = qTe + qTr;
    end
    switch type
        case 'Domain'
            lhs = integrateElementalLHS(f,test,trial,mesh,quadOrder);
            LHS = assembleMatrix(lhs,test,trial);
        case 'Boundary'
            bMesh          = mesh.createSingleBoundaryMesh();
            [bTest,iGlob]  = restrictFunc(test);
            [bTrial,jGlob] = restrictFunc(trial);
            lhsLoc = IntegrateLHS(f,bTest,bTrial,bMesh,'Domain',quadOrder);
            [iLoc,jLoc,vals] = find(lhsLoc);
            LHS = sparse(iGlob(iLoc),jGlob(jLoc),vals, test.nDofs,trial.nDofs);
    end
end

function lhs = integrateElementalLHS(f,test,trial,mesh,quadOrder)
    quad = Quadrature.create(mesh,quadOrder);
    xV = quad.posgp;
    w  = quad.weigp;
    lhs    = zeros(test.nDofsElem,trial.nDofsElem,mesh.nelem);
    detJ   = DetJacobian(mesh);
    v = @(i) Test(test,i);
    u = @(j) Test(trial,j);
    for i = 1:test.nDofsElem
        for j = 1:trial.nDofsElem
            int = (f(u(j),v(i)).*detJ)*w';
            lhs(i,j,:) = lhs(i,j,:) + int.evaluate(xV);
        end
    end
end

function A = assembleMatrix(Aelem,f1,f2)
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

function [bFunc, dofs] = restrictFunc(func)
    if func.mesh.kFace == 0
        [bFunc, dofs] = func.restrictToBoundary();
    else % Already defined on the boundary
        bFunc = func;
        dofs  = 1:func.nDofs;
    end
end