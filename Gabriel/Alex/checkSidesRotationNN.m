function checkSidesRotationNN(file,nPoints,h)
if nargin < 1 || isempty(file)
    file = 'latticeSidesRotationNN_Adam_64x3_cholesky.mat';
end
if nargin < 2 || isempty(nPoints)
    nPoints = 2000;
end
if nargin < 3 || isempty(h)
    h = 1e-6;
end
q = load(file);
rng(1);
m1    = 0.05 + 0.9*rand(nPoints,1);
m2    = 0.05 + 0.9*rand(nPoints,1);
theta = pi*(rand(nPoints,1)-0.5);
X     = [m1,m2,theta];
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
Yperiod = q.surrogate.computeOutputValues([m1,m2,theta+pi]);
fprintf('Period, theta against theta + 180 degrees: %.4e\n',relativeDifference(Y,Yperiod));
Yswap = q.surrogate.computeOutputValues([m2,m1,theta-pi/2]);
fprintf('Swap, (m1,m2,theta) against (m2,m1,theta - 90 degrees): %.4e\n',relativeDifference(Y,Yswap));
Ymirror = q.surrogate.computeOutputValues([m1,m2,-theta]).*[1 1 1 -1 -1 1];
fprintf('Mirror in y, (m1,m2,theta) against (m1,m2,-theta): %.4e\n',relativeDifference(Y,Ymirror));
Ystart  = q.surrogate.computeOutputValues([m1,m2,zeros(nPoints,1)]);
Yturned = turnComponents(Ystart,theta);
rel     = vecnorm(Y-Yturned)./max(vecnorm(Yturned),eps);
disp(array2table(rel,'VariableNames',names,'RowNames',{'network at theta against network at 0 turned by theta'}))
fprintf('Turn, global: %.4e\n',relativeDifference(Y,Yturned));
edges = linspace(-90,90,5);
for k = 1:numel(edges)-1
    rows = rad2deg(theta) >= edges(k) & rad2deg(theta) < edges(k+1);
    fprintf('   theta from %g to %g degrees: %.4e\n',edges(k),edges(k+1),relativeDifference(Y(rows,:),Yturned(rows,:)));
end
m     = 0.05 + 0.9*rand(nPoints,1);
Yaxis = q.surrogate.computeOutputValues([m,m,zeros(nPoints,1)+pi/4]);
fprintf('At 45 degrees with m1 = m2: C1111 against C2222 %.4e, largest |C1112|, |C2212| %.4e\n', ...
    norm(Yaxis(:,1)-Yaxis(:,2))/norm(Yaxis(:,1)),max(abs(Yaxis(:,4:5)),[],'all'));
end

function e = relativeDifference(A,B)
e = norm(A-B,'fro')/max(norm(B,'fro'),eps);
end

function Yt = turnComponents(Y,theta)
n = numel(theta);
T = zeros(2,2,n);
T(1,1,:) = cos(theta);
T(1,2,:) = -sin(theta);
T(2,1,:) = sin(theta);
T(2,2,:) = cos(theta);
index = [1 1 1 1; 2 2 2 2; 1 1 2 2; 1 1 1 2; 2 2 1 2; 1 2 1 2];
C     = zeros(2,2,2,2,n);
for c = 1:6
    i = index(c,1); j = index(c,2); p = index(c,3); q = index(c,4);
    C(i,j,p,q,:) = Y(:,c); C(j,i,p,q,:) = Y(:,c); C(i,j,q,p,:) = Y(:,c); C(j,i,q,p,:) = Y(:,c);
    C(p,q,i,j,:) = Y(:,c); C(q,p,i,j,:) = Y(:,c); C(p,q,j,i,:) = Y(:,c); C(q,p,j,i,:) = Y(:,c);
end
Yt = zeros(n,6);
for c = 1:6
    acc = zeros(n,1);
    for p = 1:2
        for q = 1:2
            for r = 1:2
                for s = 1:2
                    acc = acc + squeeze(T(index(c,1),p,:)).*squeeze(T(index(c,2),q,:)).*squeeze(T(index(c,3),r,:)).*squeeze(T(index(c,4),s,:)).*squeeze(C(p,q,r,s,:));
                end
            end
        end
    end
    Yt(:,c) = acc;
end
end