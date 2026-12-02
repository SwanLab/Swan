function err = checkTSurrogate(surrogate,aMax,nPoints,seed)
if nargin < 2 || isempty(aMax)
    aMax = 2;
end
if nargin < 3 || isempty(nPoints)
    nPoints = 200;
end
if nargin < 4 || isempty(seed)
    seed = 1;
end
rng(seed);
X = [rand(nPoints,1),aMax*(2*rand(nPoints,1)-1),rand(nPoints,1)];
X = X(X(:,1) > 1e-3 & X(:,1) < 1-1e-3,:);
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
disp(table(err,'RowNames',{'rho','a','t'},'VariableNames',{'relativeDifference'}))
end