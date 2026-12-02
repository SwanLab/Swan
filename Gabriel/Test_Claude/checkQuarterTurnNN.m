function checkQuarterTurnNN(file,wrapperFile,nPoints,h)
if nargin < 1 || isempty(file)
    file = 'latticeQuarterTurnOnlyTNN_Adam_64x3_cholesky.mat';
end
if nargin < 2 || isempty(wrapperFile)
    wrapperFile = 'latticeQuarterTurnTNN_Adam_64x3_cholesky.mat';
end
if nargin < 3 || isempty(nPoints)
    nPoints = 2000;
end
if nargin < 4 || isempty(h)
    h = 1e-6;
end
q = load(file);
rng(1);
rho = 0.1 + 0.85*rand(nPoints,1);
a   = 0.02 + 0.96*rand(nPoints,1);
t   = 0.05 + 0.9*rand(nPoints,1);
X   = [rho,a,t];
names = {'C1111','C2222','C1122','C1112','C2212','C1212'};
[Y,dY] = q.surrogate.computeOutputValuesAndGradient(X);
err    = zeros(3,1);
maxAbs = zeros(3,1);
for i = 1:3
    Xp = X; Xp(:,i) = Xp(:,i) + h;
    Xm = X; Xm(:,i) = Xm(:,i) - h;
    fd = (q.surrogate.computeOutputValues(Xp) - q.surrogate.computeOutputValues(Xm))/(2*h);
    an = reshape(dY(i,:,:),6,[])';
    err(i)    = norm(fd-an,'fro')/max(norm(an,'fro'),eps);
    maxAbs(i) = max(abs(an(:)));
end
disp(table(err,maxAbs,'RowNames',q.parameterNames(:),'VariableNames',{'gradientError','largestDerivative'}))
z      = zeros(nPoints,1);
Ystart = q.surrogate.computeOutputValues([rho,z,t]);
Yend   = q.surrogate.computeOutputValues([rho,z+1,1-t]);
rel    = vecnorm(Ystart-Yend)./max(vecnorm(Ystart),eps);
disp(array2table(rel,'VariableNames',names,'RowNames',{'a = 0 with t against a = 1 with 1-t'}))
fprintf('Seam, global: %.4e\n',norm(Ystart-Yend,'fro')/norm(Ystart,'fro'));
Ymirror = q.surrogate.computeOutputValues([rho,1-a,1-t]).*[1 1 1 -1 -1 1];
fprintf('Mirror in y, (a,t) against (1-a,1-t): %.4e\n',norm(Y-Ymirror,'fro')/norm(Y,'fro'));
Yaxis = q.surrogate.computeOutputValues([rho,z+0.5,z+0.5]);
fprintf('At a = 0.5, t = 0.5: C1111 against C2222 %.4e, largest |C1112|, |C2212| %.4e\n', ...
    norm(Yaxis(:,1)-Yaxis(:,2))/norm(Yaxis(:,1)),max(abs(Yaxis(:,4:5)),[],'all'));
if isfile(wrapperFile)
    w  = load(wrapperFile);
    Yw = w.surrogate.computeOutputValues([rho,a,z,t]);
    rel = vecnorm(Y-Yw)./max(vecnorm(Yw),eps);
    disp(array2table(rel,'VariableNames',names,'RowNames',{'trained on turned cells against turned tensor'}))
    fprintf('Trained on turned cells against turned tensor, global: %.4e\n',norm(Y-Yw,'fro')/norm(Yw,'fro'));
else
    fprintf('%s not found, comparison skipped\n',wrapperFile);
end
end