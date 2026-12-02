function checkQuarterTurnSurrogate(file,parallelogramFile,nPoints,h)
if nargin < 1 || isempty(file)
    file = 'latticeQuarterTurnTNN_Adam_64x3_cholesky.mat';
end
if nargin < 2 || isempty(parallelogramFile)
    parallelogramFile = 'latticeParallelogramTNN_Adam_64x3_cholesky.mat';
end
if nargin < 3 || isempty(nPoints)
    nPoints = 500;
end
if nargin < 4 || isempty(h)
    h = 1e-6;
end
q = load(file);
p = load(parallelogramFile);
rng(1);
rho = 0.2 + 0.75*rand(nPoints,1);
a   = 0.05 + 0.9*rand(nPoints,1);
s   = 1.4*rand(nPoints,1) - 0.7;
t   = 0.1 + 0.8*rand(nPoints,1);
X   = [rho,a,s,t];
names = {'C1111','C2222','C1122','C1112','C2212','C1212'};
[Y,dY] = q.surrogate.computeOutputValuesAndGradient(X);
err = zeros(4,1);
for i = 1:4
    Xp = X; Xp(:,i) = Xp(:,i) + h;
    Xm = X; Xm(:,i) = Xm(:,i) - h;
    fd = (q.surrogate.computeOutputValues(Xp) - q.surrogate.computeOutputValues(Xm))/(2*h);
    an = reshape(dY(i,:,:),6,[])';
    err(i) = norm(fd-an,'fro')/max(norm(an,'fro'),eps);
end
disp(table(err,'RowNames',q.parameterNames(:),'VariableNames',{'gradientError'}))
aHalf = 0.5*rand(nPoints,1);
Ynew  = q.surrogate.computeOutputValues([rho,aHalf,s,t]);
Yold  = p.surrogate.computeOutputValues([rho,aHalf./(1-aHalf),s,t]);
fprintf('Same cell in both matrices (a from 0 to 0.5 against old a/(1-a)): %.4e\n',norm(Ynew-Yold,'fro')/norm(Yold,'fro'));
z      = zeros(nPoints,1);
Ystart = q.surrogate.computeOutputValues([rho,z,z,t]);
Yend   = q.surrogate.computeOutputValues([rho,z+1,z,1-t]);
rel    = vecnorm(Ystart-Yend)./max(vecnorm(Ystart),eps);
disp(array2table(rel,'VariableNames',names,'RowNames',{'a = 0 with t against a = 1 with 1-t'}))
Ymirror = q.surrogate.computeOutputValues([rho,1-a,s,1-t]).*[1 1 1 -1 -1 1];
fprintf('Mirror in y, (a,s,t) against (1-a,s,1-t): %.4e\n',norm(Y-Ymirror,'fro')/norm(Y,'fro'));
end