function checkParallelogramSurrogate(file,turnFile,nPoints,h)
if nargin < 1 || isempty(file)
    file = 'latticeParallelogramNN_Adam_64x3_cholesky.mat';
end
if nargin < 2 || isempty(turnFile)
    turnFile = 'latticeSquareTurnNN_Adam_64x3_cholesky.mat';
end
if nargin < 3 || isempty(nPoints)
    nPoints = 500;
end
if nargin < 4 || isempty(h)
    h = 1e-6;
end
p = load(file);
t = load(turnFile);
rng(1);
rho = 0.2 + 0.75*rand(nPoints,1);
a   = 2*rand(nPoints,1) - 1;
s   = 1.4*rand(nPoints,1) - 0.7;
mU  = latticeXiSettings().hole.mU;
[xiMin,xiMax] = XiLatticeDatasetGenerator.computeXiBounds(sqrt(1-rho),mU);
xi  = xiMin + (0.1 + 0.8*rand(nPoints,1)).*(xiMax-xiMin);
X   = [rho,a,s,xi];
[~,dY] = p.surrogate.computeOutputValuesAndGradient(X);
err = zeros(4,1);
for i = 1:4
    Xp = X; Xp(:,i) = Xp(:,i) + h;
    Xm = X; Xm(:,i) = Xm(:,i) - h;
    fd = (p.surrogate.computeOutputValues(Xp) - p.surrogate.computeOutputValues(Xm))/(2*h);
    an = reshape(dY(i,:,:),6,[])';
    err(i) = norm(fd-an,'fro')/max(norm(an,'fro'),eps);
end
disp(table(err,'RowNames',{'rho','a','s','xi'},'VariableNames',{'gradientError'}))
X0    = [rho,a,zeros(nPoints,1),xi];
Ypar  = p.surrogate.computeOutputValues(X0);
Yturn = t.surrogate.computeOutputValues([rho,a,xi]);
names = {'C1111','C2222','C1122','C1112','C2212','C1212'};
rel   = vecnorm(Ypar-Yturn)./max(vecnorm(Yturn),eps);
disp(array2table(rel,'VariableNames',names,'RowNames',{'s = 0 vs turn network'}))
fprintf('Global relative difference at s = 0: %.4e\n',norm(Ypar-Yturn,'fro')/norm(Yturn,'fro'));
end