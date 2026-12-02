function err = checkHoleSidesSurrogate(surrogate,nPoints,seed,mL,mU)
if nargin < 2 || isempty(nPoints)
    nPoints = 200;
end
if nargin < 3 || isempty(seed)
    seed = 1;
end
if nargin < 4 || isempty(mL)
    mL = 0.1;
end
if nargin < 5 || isempty(mU)
    mU = latticeXiSettings().hole.mU;
end
rng(seed);
X = [mL + (mU-mL)*rand(nPoints,2), 1.6*rand(nPoints,1) - 0.8];
[~,dY] = surrogate.computeOutputValuesAndGradient(X);
h   = 1e-6;
err = zeros(size(X,2),1);
for k = 1:size(X,2)
    Xp = X; Xp(:,k) = Xp(:,k) + h;
    Xm = X; Xm(:,k) = Xm(:,k) - h;
    fd = (surrogate.computeOutputValues(Xp) - surrogate.computeOutputValues(Xm))/(2*h);
    an = reshape(dY(k,:,:),size(dY,2),[])';
    err(k) = norm(fd-an,'fro')/max(norm(an,'fro'),eps);
end
disp(table(err,'RowNames',{'m1','m2','a'},'VariableNames',{'relativeDifference'}))
end