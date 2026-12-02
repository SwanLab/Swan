function report = verifyLatticeHomogenization(settings,rho,aValues,bValues)
    if nargin < 1 || isempty(settings)
        settings = latticeSettings();
    end
    if nargin < 2 || isempty(rho)
        rho = 0.5;
    end
    if nargin < 3 || isempty(aValues)
        aValues = [0.3,0.6,0.9];
    end
    if nargin < 4 || isempty(bValues)
        bValues = [0.5,2];
    end
    model = LatticeDatasetGenerator(settings);
    cases = createCases(aValues,bValues,settings.material);
    nCases = numel(cases);
    test = strings(nCases,1);
    a = zeros(nCases,1);
    b = zeros(nCases,1);
    relError = zeros(nCases,1);
    minEigenvalue = zeros(nCases,1);
    time = zeros(nCases,1);
    for i = 1:nCases
        tStart = tic;
        [relError(i),C] = cases(i).check(model,rho,cases(i).a,cases(i).b);
        time(i) = toc(tStart);
        test(i) = cases(i).name;
        a(i) = cases(i).a;
        b(i) = cases(i).b;
        minEigenvalue(i) = min(eig(toMandel(C)));
    end
    report = table(test,a,b,relError,minEigenvalue,time);
    disp(report)
end

function cases = createCases(aValues,bValues,material)
    cases = struct('name',{},'a',{},'b',{},'check',{});
    cases(end+1) = createCase("solidLimit",max(aValues),max(bValues),@(m,~,a,b) checkSolidLimit(m,a,b,material));
    for b = bValues
        cases(end+1) = createCase("orthotropy",0,b,@checkOrthotropy);
    end
    for a = aValues
        cases(end+1) = createCase("diagonalSymmetry",a,1,@checkDiagonalSymmetry);
    end
    bMirror = unique(max(bValues,1./bValues));
    bMirror = bMirror(bMirror > 1);
    for a = aValues
        for b = bMirror
            cases(end+1) = createCase("inverseB",a,b,@checkInverseB);
        end
    end
    for a = aValues(aValues > 0)
        for b = unique(bValues)
            cases(end+1) = createCase("mirrorA",a,b,@checkMirrorA);
        end
    end
end

function c = createCase(name,a,b,check)
    c = struct('name',name,'a',a,'b',b,'check',check);
end

function [err,C] = checkOrthotropy(model,rho,a,b)
    C = model.computeHomogenizationAt(rho,a,b);
    M = toMandel(C);
    isNormal = isNormalComponent(size(C,1));
    err = norm(M(isNormal,~isNormal),'fro')/norm(M,'fro');
end

function [err,C] = checkDiagonalSymmetry(model,rho,a,b)
    C = model.computeHomogenizationAt(rho,a,b);
    err = relativeDifference(TensorSymmetry.swapAxes(C),C);
end

function [err,C] = checkInverseB(model,rho,a,b)
    C = model.computeHomogenizationAt(rho,a,b);
    Cinv = model.computeHomogenizationAt(rho,a,1/b);
    err = relativeDifference(Cinv,TensorSymmetry.swapAxes(C));
end

function [err,C] = checkMirrorA(model,rho,a,b)
    C = model.computeHomogenizationAt(rho,a,b);
    Cneg = model.computeHomogenizationAt(rho,-a,b);
    err = relativeDifference(Cneg,TensorSymmetry.reflect(C,2));
end

function [err,C] = checkSolidLimit(model,a,b,material)
    C        = model.computeHomogenizationAt(1,a,b);
    N        = size(C,1);
    mu       = material.E/(2*(1+material.nu));
    kappa    = material.E/(N*(1-(N-1)*material.nu));
    lambda   = kappa - (2/N)*mu;
    expected = toMandel(2*mu*eye4D(N) + lambda*kronEye(N));
    err      = norm(toMandel(C)-expected,'fro')/norm(expected,'fro');
end

function err = relativeDifference(A,B)
    MA = toMandel(A);
    MB = toMandel(B);
    err = norm(MA-MB,'fro')/norm(MB,'fro');
end

function isNormal = isNormalComponent(nDim)
    pairs = voigtPairs(nDim);
    isNormal = pairs(:,1) == pairs(:,2);
end