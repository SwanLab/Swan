% Anisotropic perimeter minimization with fixed volume by thresholding:
%   u^n = prox_{eps P}(chi^n) (Chambolle-Pock),  chi^{n+1} = [u^n > lambda],  |chi^{n+1}| = V,
% with P(u) = eps/2 int phi(grad u)^2. Expected optimum: the Wulff shape of phi (reflected, -W,
% for non-symmetric phi), rescaled to the area V.
%
% Usage (variables set before running override the defaults):
%   caseName = 'Circle' | 'Ellipse' | 'Segment' | 'SegmentReg' | 'Droplet';  nx = 150;  eps = 0.05;  eta = 0 (explicit) or eps;
%   run('PerimeterExperiments/PerimeterExample.m')

addpath(fileparts(mfilename('fullpath')));
if ~exist('caseName','var'), caseName = 'Ellipse'; end
if ~exist('nx','var'),       nx = 150;             end   % mesh nx x nx, h = 1/nx
if ~exist('outTag','var'),   outTag = '';          end
outDir = fullfile(fileparts(fileparts(mfilename('fullpath'))),'Output',[caseName outTag]);
if ~exist(outDir,'dir'), mkdir(outDir); end

% --- anisotropy: filter options, phi (for the cost) and the boundary of W (for the exact shape)
k  = [1;1]/sqrt(2); kp = [-k(2);k(1)];
t  = linspace(0,2*pi,400)';
switch caseName
    case 'Circle'
        epsDef = 0.05;
        s.metric = 'Ellipse'; s.A = eye(2);
        phi = @(n) vecnorm(n,2,2);
        Wb  = [cos(t) sin(t)];
    case 'Ellipse'
        epsDef = 0.05;
        R = [cosd(30) -sind(30); sind(30) cosd(30)];
        A = R*diag([2 0.5])*R';                       % det A = 1: axis ratio 2 at 30 deg
        s.metric = 'Ellipse'; s.A = A;
        phi = @(n) sqrt(sum((n*A).*n,2));
        Wb  = [cos(t) sin(t)]*sqrtm(A);
    case {'Segment','SegmentReg'}
        a = 1; b = 0.5; d = 0;
        if strcmp(caseName,'SegmentReg'), d = 0.5; end
        epsDef = 0.07;                                 % eps*d = 0.035 across k, as eps/sqrt(2) for the ellipse
        s.metric = 'Segment'; s.alpha = a; s.beta = b; s.delta = d; s.k = k;
        phi = @(n) sqrt(a^2*max(0,n*k).^2 + b^2*min(0,n*k).^2 + d^2*sum(n.^2,2));
        if d > 0                                       % W: two half-ellipses glued at xi.k = 0
            t1 = linspace(-pi/2,pi/2,200)'; t2 = linspace(pi/2,3*pi/2,200)';
            Wb = [sqrt(a^2+d^2)*cos(t1)*k' + d*sin(t1)*kp';
                  sqrt(b^2+d^2)*cos(t2)*k' + d*sin(t2)*kp'];
            Wb = -Wb;                                  % non-symmetric phi: the optimum is -W
        else
            Wb = [];                                   % degenerate: |W| = 0, Per* = 0
        end
    case 'Droplet'
        epsDef = 0.05;
        a = 2;
        s.metric = 'Droplet'; s.a = a; s.k = k;
        phi = @(n) max(vecnorm(n,2,2), a*(n*k));
        g   = acos(1/a); tk = atan2(k(2),k(1));        % W = conv(B_1 U {a k}): arc + two tangents
        ta  = linspace(tk+g,tk+2*pi-g,400)';
        Wb  = -[cos(ta) sin(ta); a*k'];                % non-symmetric phi: the optimum is -W
end
if ~exist('eps','var') || eps < 1e-3, eps = epsDef; end
if ~exist('eta','var'), eta = eps; end                 % eta = 0: explicit CP (lumped L2 metric on U)
tolCP   = 1e-5;
if eta == 0, tolCP = 1e-7; end                         % same inner accuracy (~5e-6) as eta > 0 with 1e-5
if ~exist('nOptMax','var'), nOptMax = 300; end
nStill = 3;                            % stop when chi is unchanged nStill times

% --- mesh, operators (diagnostics), initial square
mesh = TriangleMesh(1,1,nx,nx);
x    = mesh.coord;
[M,Ge,ar] = assembleP1(mesh);
mL   = full(sum(M,2));
chi  = LagrangianFunction.create(mesh,1,'P1');
chi.setFValues(double(abs(x(:,1)-0.5)<=1/6 & abs(x(:,2)-0.5)<=1/6));
V    = mL'*chi.fValues;

s.mesh = mesh; s.epsilon = eps; s.tol = tolCP;
if exist('linSolver','var'), s.linSolver = linSolver; end   % 'chol' (default) or 'amg' (PCG + AMG)
s.eta  = eta;                                          % H1 metric on U: tau = 0.95*eta, mesh-independent
filter = FilterPDEChambollePockContinue(s);

% --- exact solution: |W| and centroid of W from its boundary polygon
if isempty(Wb)
    areaW = 0; cW = [0 0];
else
    [areaW,cW] = polygonAreaCentroid(Wb);
end
perStar = 2*sqrt(V*areaW);
rW      = sqrt(V/max(areaW,eps^2));

% --- thresholding loop
U = chi.fValues; Lam = 0.5;
sq  = @(x) 1/6 - max(abs(x(:,1)-0.5),abs(x(:,2)-0.5));      % exact level set of the initial square
per = perimeter(mesh,Ge,sq(x),phi); J = NaN; nCP = 0; change = NaN;
err = shapeError(x,mL,chi.fValues,Wb,rW,cW,V);
still = 0; tic;
for it = 1:nOptMax
    chiOld = chi.fValues;
    evalc('u = filter.compute(chi,2);');
    [chiV,lambda] = projectToVolume(u.fValues,mL,V);
    chi.setFValues(chiV);
    du = u.fValues-chiOld;
    J(end+1)      = eps/2*phiEnergy(mesh,Ge,ar,u.fValues,phi) + 1/(2*eps)*(mL'*du.^2); %#ok<SAGROW>  % P_eps(chi^n)
    per(end+1)    = perimeter(mesh,Ge,u.fValues-lambda,phi);                  %#ok<SAGROW>
    nCP(end+1)    = filter.nIterCP;                                           %#ok<SAGROW>
    change(end+1) = mL'*abs(chiV-chiOld)/V;                                   %#ok<SAGROW>
    err(end+1)    = shapeError(x,mL,chiV,Wb,rW,cW,V);                         %#ok<SAGROW>
    U(:,end+1) = u.fValues; Lam(end+1) = lambda;                              %#ok<SAGROW>
    [ratio,ang] = shapeMoments(x,mL,chiV);
    fprintf('it %3d | Per = %.5f (Per* %.5f) | J = %.6f | shape err = %.4f | ratio = %.3f | angle = %5.1f | CP its = %3d | change = %.2e\n',...
        it,per(end),perStar,J(end),err(end),ratio,ang,nCP(end),change(end));
    still = (change(end) == 0)*(still+1);
    if still >= nStill, break; end
end
time = toc; nPCG = filter.nIterPCG;
nIt  = numel(per)-1;
fprintf('done: %d outer iterations, %d inner iterations, %.1f s\n',nIt,sum(nCP),time);
save(fullfile(outDir,'history.mat'),'per','J','nCP','change','err','perStar','V','eps','eta','nx','nPCG','Lam','U','time','caseName');

% --- snapshots: 0, four intermediate, final
snapIt = unique([0 round(nIt*[0.04 0.12 0.3 0.6]) nIt]);
xc  = (mL'*(chi.fValues.*x))/V;
nS  = numel(snapIt);
fig = figure('Position',[0 0 300*nS 620]);
for i = 1:nS
    kk = snapIt(i)+1;
    subplot(2,nS,i);
    trisurf(mesh.connec,x(:,1),x(:,2),zeros(size(x,1),1),double(U(:,kk)>Lam(kk)),...
        'EdgeColor','none','FaceColor','interp'); view(2); axis equal tight; hold on
    seg = contourSegments(mesh,U(:,kk)-Lam(kk));
    plot3([seg(:,1) seg(:,3)]',[seg(:,2) seg(:,4)]',ones(2,size(seg,1)),'r-','LineWidth',1.5);
    if ~isempty(Wb)
        E = xc + rW*(Wb-cW);
        plot3(E(:,1),E(:,2),ones(size(E,1),1),'c--','LineWidth',1);
    end
    colormap(gray); caxis([0 1]);
    title(sprintf('\\chi, it %d, Per = %.4f',snapIt(i),per(kk)));
    subplot(2,nS,nS+i);
    trisurf(mesh.connec,x(:,1),x(:,2),zeros(size(x,1),1),U(:,kk),...
        'EdgeColor','none','FaceColor','interp'); view(2); axis equal tight;
    colormap(gray); caxis([0 1]);
    title(sprintf('u, it %d',snapIt(i)));
end
exportgraphics(fig,fullfile(outDir,'iterations.png'),'Resolution',120);

fig2 = figure('Position',[0 0 1500 380]);
subplot(1,3,1);
plot(0:nIt,per,'o-','MarkerSize',3); hold on
yline(perStar,'r--',sprintf('Per^* = %.4f',perStar));
xlabel('outer iteration'); ylabel('Per_\phi'); title('Anisotropic perimeter'); grid on
subplot(1,3,2);
plot(1:nIt,J(2:end),'o-','MarkerSize',3);
xlabel('outer iteration'); ylabel('P_\epsilon(\chi^n)'); title('Regularized energy'); grid on
subplot(1,3,3);
semilogy(0:nIt,err,'o-','MarkerSize',3);
xlabel('outer iteration'); ylabel('|\chi \Delta \chi^*| / V'); title('Shape error'); grid on
exportgraphics(fig2,fullfile(outDir,'cost.png'),'Resolution',120);

% ------------------------------------------------------------------------
function [chi,lambda] = projectToVolume(u,mL,V)
    lLb = min(u); lUb = max(u);
    for i = 1:60
        lambda = (lLb+lUb)/2;
        chi = double(u > lambda);
        if mL'*chi > V, lLb = lambda; else, lUb = lambda; end
    end
end

function e = shapeError(x,mL,chi,Wb,rW,cW,V)
    % area of the symmetric difference with the exact shape of area V placed at the barycenter of chi
    if isempty(Wb), e = NaN; return; end
    xc = (mL'*(chi.*x))/V;
    E  = xc + rW*(Wb-cW);
    chiStar = double(inpolygon(x(:,1),x(:,2),E(:,1),E(:,2)));
    e = mL'*abs(chi-chiStar)/V;
end

function [ratio,ang] = shapeMoments(x,mL,chi)
    w  = mL.*chi; V = sum(w);
    d  = x - (w'*x)/V;
    [Q,L] = eig((d.*w)'*d/V); [l,i] = sort(diag(L),'descend'); q = Q(:,i(1));
    ratio = sqrt(l(1)/l(2));
    ang   = mod(atan2d(q(2),q(1)),180);
end

function [A,c] = polygonAreaCentroid(P)
    xx = P(:,1); yy = P(:,2); x2 = circshift(xx,-1); y2 = circshift(yy,-1);
    cr = xx.*y2 - x2.*yy;
    A  = sum(cr)/2;
    c  = [sum((xx+x2).*cr) sum((yy+y2).*cr)]/(6*A);
    A  = abs(A);
end

function P = perimeter(mesh,Ge,f,phi)
    % sum over crossed triangles of segment length * phi(grad u/|grad u|) = phi(-nu), nu outward of {u > lambda}
    [seg,el] = contourSegments(mesh,f);
    g = zeros(numel(el),2);
    for i = 1:numel(el)
        g(i,:) = (Ge(:,:,el(i))*f(mesh.connec(el(i),:)))';
    end
    P = sum(vecnorm(seg(:,1:2)-seg(:,3:4),2,2).*phi(g./vecnorm(g,2,2)));
end

function [seg,el] = contourSegments(mesh,f)
    c = mesh.connec; X = mesh.coord;
    seg = zeros(size(c,1),4); el = zeros(size(c,1),1); n = 0;
    edges = [1 2; 2 3; 3 1];
    for e = 1:size(c,1)
        p = zeros(2,2); kk = 0;
        for j = 1:3
            a = c(e,edges(j,1)); b = c(e,edges(j,2));
            if (f(a) > 0) ~= (f(b) > 0)
                tt = f(a)/(f(a)-f(b));
                kk = kk+1; p(kk,:) = X(a,:) + tt*(X(b,:)-X(a,:));
                if kk == 2, break; end
            end
        end
        if kk == 2
            n = n+1; seg(n,:) = [p(1,:) p(2,:)]; el(n) = e;
        end
    end
    seg = seg(1:n,:); el = el(1:n);
end

function [M,Ge,ar] = assembleP1(mesh)
    % consistent P1 mass, element gradients of the shape functions, element areas
    c = mesh.connec; x = mesh.coord; ne = size(c,1); N = size(x,1);
    Ge = zeros(2,3,ne); ar = zeros(ne,1); I = zeros(9*ne,1); J = I; Vm = I;
    for e = 1:ne
        X = x(c(e,:),:);
        G = [ones(3,1) X] \ eye(3); Ge(:,:,e) = G(2:3,:);
        ar(e) = abs(det([X(2,:)-X(1,:); X(3,:)-X(1,:)]))/2;
        Me = ar(e)/12*(ones(3)+eye(3));
        [jj,ii] = meshgrid(c(e,:)); r = 9*(e-1)+(1:9);
        I(r) = ii(:); J(r) = jj(:); Vm(r) = Me(:);
    end
    M = sparse(I,J,Vm,N,N);
end

function E = phiEnergy(mesh,Ge,ar,u,phi)
    % int phi(grad u)^2, exact for P1 (phi is 1-homogeneous, grad u constant per element)
    g = squeeze(sum(Ge.*reshape(u(mesh.connec)',1,3,[]),2))';
    E = ar'*phi(g).^2;
end
