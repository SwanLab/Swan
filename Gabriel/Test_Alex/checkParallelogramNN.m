function checkParallelogramNN(file,referenceFile,nPoints,h)
if nargin < 1 || isempty(file)
    file = 'latticeParallelogramNN_Adam_128x3_cholesky.mat';
end
if nargin < 2 || isempty(referenceFile)
    referenceFile = 'latticeSidesRotationNN_Adam_64x3_cholesky.mat';
end
if nargin < 3 || isempty(nPoints)
    nPoints = 2000;
end
if nargin < 4 || isempty(h)
    h = 1e-6;
end
q = load(file);
rng(1);
m1    = 0.05 + 0.9*rand(nPoints,1);
m2    = 0.05 + 0.9*rand(nPoints,1);
angle = -40 + 170*rand(nPoints,1);
a     = sind(angle)./(sind(angle)+cosd(angle));
s     = 0.6*(2*rand(nPoints,1)-1);
r     = 1.5.^(2*rand(nPoints,1)-1);
X     = [m1,m2,a,s,r];
[Y,dY] = q.surrogate.computeOutputValuesAndGradient(X);
err    = zeros(5,1);
for i = 1:5
    Xp = X; Xp(:,i) = Xp(:,i) + h;
    Xm = X; Xm(:,i) = Xm(:,i) - h;
    fd = (q.surrogate.computeOutputValues(Xp) - q.surrogate.computeOutputValues(Xm))/(2*h);
    an = reshape(dY(i,:,:),6,[])';
    err(i) = norm(fd-an,'fro')/max(norm(an,'fro'),eps);
end
disp(table(err,'RowNames',q.parameterNames(:),'VariableNames',{'gradientError'}))
twin  = TurnBoostStretchTransformation().computeTwin(X);
Ytwin = q.surrogate.computeOutputValues(twin);
fprintf('Twin, (m1,m2,a,s,r) against (m2,m1,a turned 90 degrees,-s,1/r): %.4e\n',relativeDifference(Y,Ytwin));
Ymirror = q.surrogate.computeOutputValues([m1,m2,-a./(1-2*a),-s,r]).*[1 1 1 -1 -1 1];
fprintf('Mirror in y, (m1,m2,a,s,r) against (m1,m2,a of the opposite angle,-s,r): %.4e\n',relativeDifference(Y,Ymirror));
far    = [m1,m2,1e6*ones(nPoints,1),s,r];
farNeg = [m1,m2,-1e6*ones(nPoints,1),s,r];
fprintf('Large a, a = 1e6 against a = -1e6: %.4e\n',relativeDifference(q.surrogate.computeOutputValues(far),q.surrogate.computeOutputValues(farNeg)));
if isfile(referenceFile)
    ref   = load(referenceFile);
    Xs    = [m1,m2,a,zeros(nPoints,1),ones(nPoints,1)];
    Ynew  = q.surrogate.computeOutputValues(Xs);
    Yref  = ref.surrogate.computeOutputValues([m1,m2,deg2rad(angle)]);
    fprintf('Square cell (s = 0, r = 1) against the network %s: %.4e\n',referenceFile,relativeDifference(Ynew,Yref));
end
end

function e = relativeDifference(A,B)
e = norm(A-B,'fro')/max(norm(B,'fro'),eps);
end