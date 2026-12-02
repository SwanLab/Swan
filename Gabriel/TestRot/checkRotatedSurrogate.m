function checkRotatedSurrogate(file,h)
if nargin < 1 || isempty(file)
    file = 'latticeRotNN_Adam_64x3_cholesky.mat';
end
if nargin < 2 || isempty(h)
    h = 1e-6;
end
v = load(file);
s = v.surrogate;
rng(1);
n     = 50;
X     = [0.3 + 0.65*rand(n,1), rand(n,1), pi*(rand(n,1)-0.5)];
[Y,dY] = s.computeOutputValuesAndGradient(X);
err = zeros(3,1);
for i = 1:3
    Xp = X; Xp(:,i) = Xp(:,i) + h;
    Xm = X; Xm(:,i) = Xm(:,i) - h;
    fd = (s.computeOutputValues(Xp) - s.computeOutputValues(Xm))/(2*h);
    an = squeeze(dY(i,:,:))';
    err(i) = norm(fd-an,'fro')/max(norm(an,'fro'),eps);
end
disp(table(err,'RowNames',{'rho','t','alpha'},'VariableNames',{'gradientError'}))
X0  = [0.6, 0.5, 0];
Y0  = s.computeOutputValues(X0);
Y90 = s.computeOutputValues([0.6, 0.5, pi/2]);
Y180 = s.computeOutputValues([0.6, 0.5, pi]);
fprintf('alpha = 0    : %s\n',mat2str(Y0,4));
fprintf('alpha = pi/2 : %s   (C1111 and C2222 should swap)\n',mat2str(Y90,4));
fprintf('alpha = pi   : %s   (should equal alpha = 0)\n',mat2str(Y180,4));
end