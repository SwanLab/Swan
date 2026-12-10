% Anisotropic perimeter Per_phi, phi(n) = sqrt(n.A n), with fixed volume.
% Expected optimum: Wulff shape {x.A^{-1}x <= 1} rescaled to the area V, an ellipse
% with axis ratio sqrt(lmax/lmin) oriented along the eigenvector of lmax.
% Thresholding: u = prox(chi) via Chambolle-Pock, chi = [u > lambda], |chi| = V.

addpath(fileparts(mfilename('fullpath')));
if ~exist('outTag','var'), outTag = ''; end
outDir = fullfile(fileparts(fileparts(mfilename('fullpath'))),'Output',['Ellipse' outTag]);
if ~exist(outDir,'dir'), mkdir(outDir); end

% --- parameters
if ~exist('nx','var'),  nx  = 150;  end   % mesh nx x nx, h = 1/nx
theta = 30;                  % orientation of the long axis (deg)
R     = [cosd(theta) -sind(theta); sind(theta) cosd(theta)];
A     = R*diag([2 0.5])*R';  % det A = 1: axis ratio 2, |W| = pi
if ~exist('eps','var') || eps < 1e-3, eps = 0.05; end   % filter length: eps*sqrt(2) along the long axis, eps/sqrt(2) along the short one
tolCP = 1e-5;
nOptMax = 300; nStill = 3;   % stop when chi has not changed for nStill iterations

% --- mesh, operators (for diagnostics), initial square
mesh = TriangleMesh(1,1,nx,nx);
x    = mesh.coord;
[KA,M,Ge] = assembleP1(mesh,A);
mL   = full(sum(M,2));
chi  = LagrangianFunction.create(mesh,1,'P1');
chi.setFValues(double(abs(x(:,1)-0.5)<=1/6 & abs(x(:,2)-0.5)<=1/6));
V    = mL'*chi.fValues;
phi  = @(n) sqrt(sum((n*A).*n,2));

s.mesh = mesh; s.metric = 'Ellipse'; s.A = A; s.epsilon = eps; s.tol = tolCP;
s.eta  = eps;                 % H1 metric on U: tau = 0.95*eta, mesh-independent steps
filter = FilterPDEChambollePockContinue(s);

% --- exact solution
rW      = sqrt(V/pi);                          % |W| = pi*sqrt(det A) = pi
perStar = 2*sqrt(V*pi);

% --- thresholding loop
U = chi.fValues; Lam = 0.5;                    % stored u^n and lambda^n (column n+1 = iteration n)
per = perimeter(mesh,Ge,chi.fValues-0.5,phi); J = NaN; nCP = 0; change = NaN;
[ratio,ang] = shapeMoments(x,mL,chi.fValues); ang = NaN;   % square: no preferred axis
still = 0;
for it = 1:nOptMax
    chiOld = chi.fValues;
    evalc('u = filter.compute(chi,2);');
    [chiV,lambda] = projectToVolume(u.fValues,mL,V);
    chi.setFValues(chiV);
    du = u.fValues-chiOld;
    J(end+1)      = eps/2*(u.fValues'*KA*u.fValues) + 1/(2*eps)*(mL'*du.^2); %#ok<SAGROW>  % P_eps(chi^{n})
    per(end+1)    = perimeter(mesh,Ge,u.fValues-lambda,phi);                  %#ok<SAGROW>
    nCP(end+1)    = filter.nIterCP;                                           %#ok<SAGROW>
    change(end+1) = mL'*abs(chiV-chiOld)/V;                                   %#ok<SAGROW>
    [ratio(end+1),ang(end+1)] = shapeMoments(x,mL,chiV);                      %#ok<SAGROW>
    U(:,end+1) = u.fValues; Lam(end+1) = lambda;                              %#ok<SAGROW>
    fprintf('it %3d | Per = %.5f (Per* %.5f) | J = %.6f | ratio = %.3f | angle = %5.1f | CP its = %4d | change = %.2e\n',...
        it,per(end),perStar,J(end),ratio(end),ang(end),nCP(end),change(end));
    still = (change(end) == 0)*(still+1);
    if still >= nStill, break; end
end
nIt = numel(per)-1;
save(fullfile(outDir,'history.mat'),'per','J','nCP','change','ratio','ang','perStar','V','eps','nx','A','Lam');

% --- snapshots: 0, four intermediate, final
snapIt = unique([0 round(nIt*[0.04 0.12 0.3 0.6]) nIt]);
xc = (mL'*(chi.fValues.*x))/V;
fig = figure('Position',[0 0 300*numel(snapIt) 620]);
nS = numel(snapIt);
for i = 1:nS
    k = snapIt(i)+1;
    subplot(2,nS,i);
    trisurf(mesh.connec,x(:,1),x(:,2),zeros(size(x,1),1),double(U(:,k)>Lam(k)),...
        'EdgeColor','none','FaceColor','interp'); view(2); axis equal tight; hold on
    seg = contourSegments(mesh,U(:,k)-Lam(k));
    plot3([seg(:,1) seg(:,3)]',[seg(:,2) seg(:,4)]',ones(2,size(seg,1)),'r-','LineWidth',1.5);
    t = linspace(0,2*pi,300); E = xc' + rW*sqrtm(A)*[cos(t); sin(t)];
    plot3(E(1,:),E(2,:),ones(size(t)),'c--','LineWidth',1);
    colormap(gray); caxis([0 1]);
    title(sprintf('\\chi, it %d, Per = %.4f',snapIt(i),per(k)));
    subplot(2,nS,nS+i);
    trisurf(mesh.connec,x(:,1),x(:,2),zeros(size(x,1),1),U(:,k),...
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
xlabel('outer iteration'); ylabel('P_\epsilon(\chi^n)'); title('Regularized energy (monotone)'); grid on
subplot(1,3,3);
yyaxis left; plot(0:nIt,ratio,'o-','MarkerSize',3); yline(2,'--'); ylabel('axis ratio');
yyaxis right; plot(0:nIt,ang,'s-','MarkerSize',3); yline(theta,':'); ylabel('angle (deg)');
xlabel('outer iteration'); title('Shape: target ratio 2, angle 30^\circ'); grid on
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

function [ratio,ang] = shapeMoments(x,mL,chi)
    w  = mL.*chi; V = sum(w);
    xc = (w'*x)/V; d = x - xc;
    C  = (d.*w)'*d/V;
    [Q,L] = eig(C); [l,i] = sort(diag(L),'descend'); q = Q(:,i(1));
    ratio = sqrt(l(1)/l(2));
    ang   = mod(atan2d(q(2),q(1)),180);
end

function P = perimeter(mesh,Ge,f,phi)
    [seg,el] = contourSegments(mesh,f);
    g = zeros(numel(el),2);
    for i = 1:numel(el)
        g(i,:) = (Ge(:,:,el(i))*f(mesh.connec(el(i),:)))';
    end
    n = g./vecnorm(g,2,2);
    P = sum(vecnorm(seg(:,1:2)-seg(:,3:4),2,2).*phi(n));
end

function [seg,el] = contourSegments(mesh,f)
    c = mesh.connec; X = mesh.coord;
    seg = zeros(size(c,1),4); el = zeros(size(c,1),1); n = 0;
    edges = [1 2; 2 3; 3 1];
    for e = 1:size(c,1)
        p = zeros(2,2); k = 0;
        for j = 1:3
            a = c(e,edges(j,1)); b = c(e,edges(j,2));
            if (f(a) > 0) ~= (f(b) > 0)
                t = f(a)/(f(a)-f(b));
                k = k+1; p(k,:) = X(a,:) + t*(X(b,:)-X(a,:));
                if k == 2, break; end
            end
        end
        if k == 2
            n = n+1; seg(n,:) = [p(1,:) p(2,:)]; el(n) = e;
        end
    end
    seg = seg(1:n,:); el = el(1:n);
end

function [KA,M,Ge] = assembleP1(mesh,A)
    c = mesh.connec; x = mesh.coord; ne = size(c,1); N = size(x,1);
    Ge = zeros(2,3,ne); I = zeros(9*ne,1); J = I; Vk = I; Vm = I;
    for e = 1:ne
        X = x(c(e,:),:);
        G = [ones(3,1) X] \ eye(3); G = G(2:3,:); Ge(:,:,e) = G;
        ar = abs(det([X(2,:)-X(1,:); X(3,:)-X(1,:)]))/2;
        Ke = ar*(G'*A*G); Me = ar/12*(ones(3)+eye(3));
        [jj,ii] = meshgrid(c(e,:)); r = 9*(e-1)+(1:9);
        I(r) = ii(:); J(r) = jj(:); Vk(r) = Ke(:); Vm(r) = Me(:);
    end
    KA = sparse(I,J,Vk,N,N); M = sparse(I,J,Vm,N,N);
end
