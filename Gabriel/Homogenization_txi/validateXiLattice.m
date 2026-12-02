function validateXiLattice(rhoValues,aValues,t)
if nargin < 1
    rhoValues = [0.4,0.8];
end
if nargin < 2
    aValues = [0,0.5];
end
if nargin < 3
    t = 0.8;
end
reference = LatticeDatasetGenerator(latticeSettings());
xiModel   = XiLatticeDatasetGenerator(latticeXiSettings());
fprintf('%6s %6s | %12s %12s %12s %12s | %8s %8s\n', ...
    'rho','a','square','C11=C22','swapXi','mirrorA','rho(t)','rho(1-t)');
for rho = rhoValues
    for a = aValues
        Cref        = reference.computeHomogenizationAt(rho,a,1);
        Csq         = xiModel.computeHomogenizationAt(rho,a,0.5);
        [Ct,rhoT]   = xiModel.computeHomogenizationAt(rho,a,t);
        [Cs,rhoS]   = xiModel.computeHomogenizationAt(rho,a,1-t);
        Cm          = xiModel.computeHomogenizationAt(rho,-a,t);
        eSquare     = relativeError(Csq,Cref);
        eIsotropic  = abs(Csq(1,1,1,1)-Csq(2,2,2,2))/abs(Csq(1,1,1,1));
        eSwap       = relativeError(Cs,TensorSymmetry.swapAxes(Ct));
        eMirror     = relativeError(Cm,TensorSymmetry.reflect(Ct,2));
        fprintf('%6.2f %6.2f | %12.2e %12.2e %12.2e %12.2e | %8.4f %8.4f\n', ...
            rho,a,eSquare,eIsotropic,eSwap,eMirror,rhoT,rhoS);
    end
end
end

function e = relativeError(C1,C2)
e = norm(C1(:)-C2(:))/norm(C2(:));
end