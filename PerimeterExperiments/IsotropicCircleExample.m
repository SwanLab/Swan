% Isotropic perimeter minimization with fixed volume (expected optimum: circle).
% Thresholding scheme: rho = prox_Per(chi) via Chambolle-Pock, chi = [rho > lambda]
% with lambda fixed by bisection so that |chi| = |chi0|.
% Cost: perimeter of {rho > lambda} (length of the P1 iso-contour).

addpath(fileparts(mfilename('fullpath')));
outDir = fullfile(fileparts(fileparts(mfilename('fullpath'))),'Output','IsotropicCircle');
if ~exist(outDir,'dir'), mkdir(outDir); end

nx = 60; mesh = TriangleMesh(1,1,nx,nx);
s.mesh = mesh; s.metric = 'Isotropic'; s.tol = 1e-5;
filter = FilterPDEChambollePockContinue(s);

x    = mesh.coord;
chi  = LagrangianFunction.create(mesh,1,'P1');
chi.setFValues(double(abs(x(:,1)-0.5)<=1/6 & abs(x(:,2)-0.5)<=1/6));
M    = IntegrateLHS(@(u,v) DP(v,u),chi,chi,mesh,'Domain');
mL   = full(sum(M,2));
vol0 = mL'*chi.fValues;

nOpt   = 30;
cost   = zeros(nOpt,1);
nCP    = zeros(nOpt,1);
change = zeros(nOpt,1);
snapIt = [1 2 3 5 nOpt];
snaps  = {struct('it',0,'rho',chi.fValues,'lambda',0.5,'per',contourLength(mesh,chi0Level(x)))};
for it = 1:nOpt
    chiOld = chi.fValues;
    evalc('rho = filter.compute(chi,2);');
    nCP(it) = filter.nIterCP;
    [chiV,lambda] = projectToVolume(rho.fValues,mL,vol0);
    chi.setFValues(chiV);
    cost(it)   = contourLength(mesh,rho.fValues-lambda);
    change(it) = norm(chiV-chiOld,1)/norm(chiOld,1);
    fprintf('it %3d | Per = %.5f | CP its = %4d | lambda = %.3f | change = %.2e\n',...
        it,cost(it),nCP(it),lambda,change(it));
    if ismember(it,snapIt)
        snaps{end+1} = struct('it',it,'rho',rho.fValues,'lambda',lambda,'per',cost(it)); %#ok<SAGROW>
    end
end

rExact   = sqrt(vol0/pi);
perExact = 2*pi*rExact;
perInit  = contourLength(mesh,chi0Level(x));
save(fullfile(outDir,'history.mat'),'cost','nCP','change','perExact','perInit','vol0');

fig = figure('Position',[0 0 1800 620]);
nS = numel(snaps);
th = linspace(0,2*pi,200);
for i = 1:nS
    sn = snaps{i};
    subplot(2,nS,i);
    trisurf(mesh.connec,x(:,1),x(:,2),zeros(size(x,1),1),double(sn.rho>sn.lambda),...
        'EdgeColor','none','FaceColor','interp'); view(2); axis equal tight; hold on
    tricontourLine(mesh,sn.rho-sn.lambda);
    plot3(0.5+rExact*cos(th),0.5+rExact*sin(th),ones(size(th)),'c--','LineWidth',1);
    colormap(gray); caxis([0 1]);
    title(sprintf('\\chi, it %d, Per = %.4f',sn.it,sn.per));
    subplot(2,nS,nS+i);
    trisurf(mesh.connec,x(:,1),x(:,2),zeros(size(x,1),1),sn.rho,...
        'EdgeColor','none','FaceColor','interp'); view(2); axis equal tight;
    colormap(gray); caxis([0 1]);
    title(sprintf('u, it %d',sn.it));
end
exportgraphics(fig,fullfile(outDir,'iterations.png'),'Resolution',120);

fig2 = figure('Position',[0 0 1000 380]);
subplot(1,2,1);
plot(0:nOpt,[perInit;cost],'o-','MarkerSize',3); hold on
yline(perExact,'r--',sprintf('circle 2\\pir = %.4f',perExact));
xlabel('outer iteration'); ylabel('perimeter'); title('Cost'); grid on
subplot(1,2,2);
semilogy(1:nOpt,max(change,1e-16),'o-','MarkerSize',3); hold on
yyaxis right; plot(1:nOpt,nCP,'s-','MarkerSize',3); ylabel('CP iterations');
yyaxis left; ylabel('||\chi^{k}-\chi^{k-1}||_1/||\chi^{k-1}||_1');
xlabel('outer iteration'); title('Change and inner CP iterations'); grid on
exportgraphics(fig2,fullfile(outDir,'cost.png'),'Resolution',120);

function f = chi0Level(x)
    f = 1/6 - max(abs(x(:,1)-0.5),abs(x(:,2)-0.5));
end

function [chi,lambda] = projectToVolume(rho,mL,vol0)
    lLb = min(rho); lUb = max(rho);
    for i = 1:60
        lambda = (lLb+lUb)/2;
        chi = double(rho > lambda);
        if mL'*chi > vol0, lLb = lambda; else, lUb = lambda; end
    end
end

function L = contourLength(mesh,f)
    seg = contourSegments(mesh,f);
    L = sum(vecnorm(seg(:,1:2)-seg(:,3:4),2,2));
end

function tricontourLine(mesh,f)
    seg = contourSegments(mesh,f);
    plot3([seg(:,1) seg(:,3)]',[seg(:,2) seg(:,4)]',ones(2,size(seg,1)),'r-','LineWidth',1.5);
end

function seg = contourSegments(mesh,f)
    c = mesh.connec; X = mesh.coord;
    seg = zeros(size(c,1),4); n = 0;
    edges = [1 2; 2 3; 3 1];
    for e = 1:size(c,1)
        p = zeros(2,2); k = 0;
        for j = 1:3
            a = c(e,edges(j,1)); b = c(e,edges(j,2));
            fa = f(a); fb = f(b);
            if (fa > 0) ~= (fb > 0)
                t = fa/(fa-fb);
                k = k+1; p(k,:) = X(a,:) + t*(X(b,:)-X(a,:));
                if k == 2, break; end
            end
        end
        if k == 2
            n = n+1; seg(n,:) = [p(1,:) p(2,:)];
        end
    end
    seg = seg(1:n,:);
end
