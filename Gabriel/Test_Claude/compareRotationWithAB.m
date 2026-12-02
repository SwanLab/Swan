function report = compareRotationWithAB(pRotation,pSlices,thetaSelected)
    if nargin < 1 || isempty(pRotation)
        pRotation = latticeRotationSettings();
    end
    if nargin < 2 || isempty(pSlices)
        pSlices = latticeSlicesSettings();
    end
    if nargin < 3 || isempty(thetaSelected)
        thetaSelected = [0 22.5 45 67.5];
    end
    dr = load(pRotation.outputFile,'rotations');
    ds = load(pSlices.outputFile,'slices');
    candidates = buildCandidates(ds.slices);
    report = arrayfun(@(r) matchRotation(r,candidates),dr.rotations,'UniformOutput',false);
    report = [report{:}];
    plotMatchError(report);
    plotInvariants(dr.rotations,candidates);
    plotDirectional(report,candidates,thetaSelected);
end

function c = buildCandidates(slices)
    parts = cell(numel(slices),1);
    for iS = 1:numel(slices)
        sl     = slices(iS);
        mirror = CellTransformation(sl.settings.transformation).getSymmetry('mirrorA');
        positive = sl.a > 0;
        aAll   = [-flip(sl.a(positive)),sl.a];
        CAll   = cat(5,flip(mirror.mapTensor(sl.C(:,:,:,:,positive,:)),5),sl.C);
        [A,B]  = ndgrid(aAll,sl.b);
        n      = numel(A);
        CAll   = reshape(CAll,2,2,2,2,n);
        M      = zeros(3,3,n);
        for k = 1:n
            M(:,:,k) = toMandel(CAll(:,:,:,:,k));
        end
        parts{iS} = struct('M',M,'xi',repmat(sl.xi,n,1),'a',A(:),'b',B(:));
    end
    parts = [parts{:}];
    c.M  = cat(3,parts.M);
    c.xi = vertcat(parts.xi);
    c.a  = vertcat(parts.a);
    c.b  = vertcat(parts.b);
end

function m = matchRotation(r,c)
    nTheta = numel(r.theta);
    m.xi       = r.xi;
    m.theta    = r.theta;
    m.Mtarget  = zeros(3,3,nTheta);
    m.errorAny = zeros(nTheta,1);
    m.errorSame = zeros(nTheta,1);
    m.bestAny  = zeros(nTheta,1);
    m.bestSame = zeros(nTheta,1);
    m.spectrumBound = zeros(nTheta,1);
    same = abs(c.xi - r.xi) < 1e-12;
    for k = 1:nTheta
        Mt = toMandel(r.C(:,:,:,:,k));
        m.Mtarget(:,:,k) = Mt;
        d  = squeeze(vecnorm(reshape(c.M - Mt,9,[]),2,1))'/norm(Mt,'fro');
        [m.errorAny(k),m.bestAny(k)] = min(d);
        dSame = d;
        dSame(~same) = Inf;
        [m.errorSame(k),m.bestSame(k)] = min(dSame);
        m.spectrumBound(k) = norm(sort(eig(c.M(:,:,m.bestAny(k))))-sort(eig(Mt)))/norm(Mt,'fro');
    end
end

function plotMatchError(report)
    figure('Color','w')
    hold on
    for m = report
        h = plot(rad2deg(m.theta),100*m.errorSame,'-','LineWidth',1.8,'DisplayName',sprintf('\\xi_{alvo} = %g, (a, b) com o mesmo \\xi',m.xi));
        plot(rad2deg(m.theta),100*m.errorAny,'--','LineWidth',1.8,'Color',h.Color,'DisplayName',sprintf('\\xi_{alvo} = %g, (a, b) com qualquer \\xi',m.xi));
    end
    xlim([0 180]);
    xticks(0:45:180);
    xlabel('\theta (graus)');
    ylabel('melhor erro relativo ||C_{ab} - C_\theta||_F / ||C_\theta||_F (%)');
    title('Quão perto (a, b) chega do tensor girado');
    grid on
    box on
    legend('Location','best');
end

function plotInvariants(rotations,c)
    xiValues = unique(c.xi)';
    figure('Color','w')
    tiledlayout(1,numel(xiValues),'TileSpacing','compact','Padding','compact');
    lambda = sortedEigenvalues(c.M);
    for xi = xiValues
        ax = nexttile;
        hold(ax,'on');
        rows = abs(c.xi - xi) < 1e-12;
        scatter(ax,lambda(rows,2),lambda(rows,1),28,lambda(rows,3),'filled','DisplayName','(a, b)');
        r = rotations(abs([rotations.xi] - xi) < 1e-12);
        if ~isempty(r)
            lr = sortedEigenvalues(toMandel(r.C0));
            plot(ax,lr(2),lr(1),'kp','MarkerSize',16,'MarkerFaceColor','y','DisplayName','\theta (qualquer \theta)');
        end
        cb = colorbar(ax);
        cb.Label.String = '\lambda_3 (menor)';
        xlabel(ax,'\lambda_2');
        ylabel(ax,'\lambda_1 (maior)');
        title(ax,sprintf('\\xi = %g',xi));
        grid(ax,'on');
        box(ax,'on');
        legend(ax,'Location','best');
    end
    sgtitle('Autovalores de C em Mandel: a rotação \theta não muda, (a, b) muda');
end

function lambda = sortedEigenvalues(M)
    n = size(M,3);
    lambda = zeros(n,3);
    for k = 1:n
        lambda(k,:) = sort(eig(M(:,:,k)),'descend')';
    end
end

function plotDirectional(report,c,thetaSelected)
    phi = linspace(0,2*pi,361)';
    figure('Color','w')
    tiledlayout(numel(report),numel(thetaSelected),'TileSpacing','compact','Padding','compact');
    for m = report
        for th = thetaSelected
            [~,k] = min(abs(rad2deg(m.theta) - th));
            j  = m.bestAny(k);
            nexttile
            polarplot(phi,directionalModulus(m.Mtarget(:,:,k),phi),'-','LineWidth',1.8,'DisplayName','\theta');
            hold on
            polarplot(phi,directionalModulus(c.M(:,:,j),phi),'--','LineWidth',1.8,'DisplayName', ...
                sprintf('\\xi = %g, a = %.2f, b = %.2f',c.xi(j),c.a(j),c.b(j)));
            title(sprintf('\\xi = %g, \\theta = %g°, erro %.0f%%',m.xi,th,100*m.errorAny(k)),'FontWeight','normal');
            legend('Location','southoutside','FontSize',7);
        end
    end
    sgtitle('Rigidez direcional E(\phi): tensor girado contra o melhor (a, b)');
end

function E = directionalModulus(M,phi)
    n = [cos(phi).^2, sin(phi).^2, sqrt(2)*cos(phi).*sin(phi)];
    E = 1./sum((n/M).*n,2);
end