function checkQuarterTurnSidesNN(file,nPoints,h)
if nargin < 1 || isempty(file)
    file = 'latticeSidesQuarterTurnNN_Adam_64x3_cholesky.mat';
end
if nargin < 2 || isempty(nPoints)
    nPoints = 2000;
end
if nargin < 3 || isempty(h)
    h = 1e-6;
end
q = load(file);
rng(1);
m1 = 0.05 + 0.9*rand(nPoints,1);
m2 = 0.05 + 0.9*rand(nPoints,1);
a  = -2 + 5*rand(nPoints,1);
X  = [m1,m2,a];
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
Ystart = q.surrogate.computeOutputValues([m1,m2,z]);
Yend   = q.surrogate.computeOutputValues([m2,m1,z+1]);
fprintf('Seam, (m1,m2) at a = 0 against (m2,m1) at a = 1: %.4e\n',relativeDifference(Ystart,Yend));
Ymirror = q.surrogate.computeOutputValues([m2,m1,1-a]).*[1 1 1 -1 -1 1];
fprintf('Mirror in y, (m1,m2,a) against (m2,m1,1-a): %.4e\n',relativeDifference(Y,Ymirror));
Yturned = turnComponents(Ystart,a);
rel     = vecnorm(Y-Yturned)./max(vecnorm(Yturned),eps);
disp(array2table(rel,'VariableNames',names,'RowNames',{'network at a against network at a = 0 turned by T(a)'}))
fprintf('Turn, global: %.4e\n',relativeDifference(Y,Yturned));
edges = [-2 0 0.5 1 3];
for k = 1:numel(edges)-1
    rows = a >= edges(k) & a < edges(k+1);
    fprintf('   a from %g to %g: %.4e\n',edges(k),edges(k+1),relativeDifference(Y(rows,:),Yturned(rows,:)));
end
m     = 0.05 + 0.9*rand(nPoints,1);
Yaxis = q.surrogate.computeOutputValues([m,m,z+0.5]);
fprintf('At a = 0.5 with m1 = m2: C1111 against C2222 %.4e, largest |C1112|, |C2212| %.4e\n', ...
    norm(Yaxis(:,1)-Yaxis(:,2))/norm(Yaxis(:,1)),max(abs(Yaxis(:,4:5)),[],'all'));
end

function e = relativeDifference(A,B)
e = norm(A-B,'fro')/max(norm(B,'fro'),eps);
end

function Yt = turnComponents(Y,a)
n     = numel(a);
k     = 1./sqrt((1-a).^2+a.^2);
T     = zeros(2,2,n);
T(1,1,:) = k.*(1-a);
T(1,2,:) = -k.*a;
T(2,1,:) = k.*a;
T(2,2,:) = k.*(1-a);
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