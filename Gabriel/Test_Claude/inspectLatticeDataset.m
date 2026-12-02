function report = inspectLatticeDataset(file,tolerance)
    if nargin < 1 || isempty(file)
        file = fullfile('latticeDataset','dataset.mat');
    end
    if nargin < 2 || isempty(tolerance)
        tolerance = 0.05;
    end
    d    = load(file);
    cube = organizeGrid(d);
    report.coverage     = checkCoverage(d,cube);
    report.positivity   = checkPositivity(cube);
    report.monotonicity = checkMonotonicity(cube);
    report.jumpsA       = checkSmoothness(cube,2,tolerance);
    report.jumpsB       = checkSmoothness(cube,3,tolerance);
    printReport(report);
    plotEigenvaluesVsRho(cube,[0 1; 0.5 1; 0.5 2; 0.9 3]);
    plotComponentMaps(cube,d.columns,0.5);
end

function cube = organizeGrid(d)
    cube.a   = unique(d.data(:,2));
    cube.b   = unique(d.data(:,3));
    cube.rho = unique(d.rhoNominal);
    [~,ia]   = ismember(d.data(:,2),cube.a);
    [~,ib]   = ismember(d.data(:,3),cube.b);
    [~,ir]   = ismember(d.rhoNominal,cube.rho);
    n        = [numel(cube.rho),numel(cube.a),numel(cube.b)];
    cube.index  = sub2ind(n,ir,ia,ib);
    cube.filled = false(n);
    cube.filled(cube.index) = true;
    cube.mandel = nan([n,3,3]);
    cube.eig    = nan([n,3]);
    cube.values = nan([n,size(d.data,2)-3]);
    cube.rhoMeasured = nan(n);
    for k = 1:size(d.data,1)
        [i,j,l] = ind2sub(n,cube.index(k));
        M = toMandel(d.tensors(:,:,:,:,k));
        cube.mandel(i,j,l,:,:)  = reshape(M,[1 1 1 3 3]);
        cube.eig(i,j,l,:)       = sort(eig((M+M')/2));
        cube.values(i,j,l,:)    = d.data(k,4:end);
        cube.rhoMeasured(i,j,l) = d.data(k,1);
    end
end

function out = checkCoverage(d,cube)
    out.nSamples   = size(d.data,1);
    out.nRho       = numel(cube.rho);
    out.nA         = numel(cube.a);
    out.nB         = numel(cube.b);
    out.complete   = all(cube.filled(:));
    out.rhoError   = max(abs(cube.rhoMeasured(:)-reshape(repmat(cube.rho,1,out.nA*out.nB),[],1)));
    out.sources    = groupcounts(d.source(:));
    out.sourceList = unique(d.source(:));
end

function out = checkPositivity(cube)
    lambdaMin = cube.eig(:,:,:,1);
    lambdaMax = cube.eig(:,:,:,3);
    ratio     = lambdaMin./lambdaMax;
    out.nonPositive = nnz(lambdaMin <= 0);
    out.minEig      = min(lambdaMin(:));
    [~,order]       = sort(ratio(:));
    out.softest     = sampleTable(cube,order(1:10),ratio(order(1:10)),'lambdaMinOverMax');
end

function out = checkMonotonicity(cube)
    trace = sum(cube.eig,4);
    dTr   = diff(trace,1,1);
    dMax  = diff(cube.eig(:,:,:,3),1,1);
    scale = max(trace,[],1);
    out.traceViolations = nnz(dTr < -1e-8*scale);
    out.maxViolations   = nnz(dMax < -1e-8*scale);
    out.nPairs          = numel(dTr);
end

function out = checkSmoothness(cube,dimension,tolerance)
    coords = {cube.rho,cube.a,log(cube.b)};
    x      = coords{dimension};
    F      = cube.mandel;
    scale  = max(abs(sum(cube.eig,4)),[],dimension);
    n      = size(F,dimension);
    dev    = zeros(size(F,1),size(F,2),size(F,3));
    for i = 2:n-1
        w   = (x(i)-x(i-1))/(x(i+1)-x(i-1));
        fi  = takeSlice(F,dimension,i);
        fl  = takeSlice(F,dimension,i-1);
        fr  = takeSlice(F,dimension,i+1);
        err = max(abs(fi-(fl+w*(fr-fl))),[],[4 5])./takeSlice(scale,dimension,1);
        dev = assignSlice(dev,dimension,i,err);
    end
    flagged   = find(dev > tolerance);
    [~,order] = sort(dev(flagged),'descend');
    flagged   = flagged(order);
    out.nFlagged = numel(flagged);
    out.maxDev   = max(dev(:));
    out.flagged  = sampleTable(cube,flagged,dev(flagged),'relativeDeviation');
    out.worst    = out.flagged(1:min(10,out.nFlagged),:);
end

function s = takeSlice(F,dimension,i)
    idx = repmat({':'},1,ndims(F));
    idx{dimension} = i;
    s = F(idx{:});
end

function F = assignSlice(F,dimension,i,value)
    idx = repmat({':'},1,ndims(F));
    idx{dimension} = i;
    F(idx{:}) = value;
end

function t = sampleTable(cube,linearIndex,value,name)
    n = [numel(cube.rho),numel(cube.a),numel(cube.b)];
    [i,j,l] = ind2sub(n,linearIndex(:));
    t = table(cube.rho(i),cube.a(j),cube.b(l),value(:),'VariableNames',{'rho','a','b',name});
end

function printReport(r)
    c = r.coverage;
    fprintf('Samples: %d (%d rho x %d a x %d b), complete cube: %d\n',c.nSamples,c.nRho,c.nA,c.nB,c.complete);
    fprintf('Max |rho measured - rho nominal|: %.2e\n',c.rhoError);
    disp(table(c.sourceList,c.sources,'VariableNames',{'source','count'}))
    p = r.positivity;
    fprintf('Non-positive eigenvalues: %d, smallest eigenvalue: %.3e\n',p.nonPositive,p.minEig);
    disp('Softest samples (lambdaMin / lambdaMax)')
    disp(p.softest)
    m = r.monotonicity;
    fprintf('Trace decreasing with rho: %d of %d pairs; lambdaMax decreasing with rho: %d\n',m.traceViolations,m.nPairs,m.maxViolations);
    fprintf('Jumps along a: %d flagged, max deviation %.3f\n',r.jumpsA.nFlagged,r.jumpsA.maxDev);
    disp(r.jumpsA.worst)
    fprintf('Jumps along b: %d flagged, max deviation %.3f\n',r.jumpsB.nFlagged,r.jumpsB.maxDev);
    disp(r.jumpsB.worst)
    summarizeFlagged(r.jumpsA.flagged,'a');
    summarizeFlagged(r.jumpsB.flagged,'b');
end

function summarizeFlagged(flagged,direction)
    if isempty(flagged)
        return
    end
    flagged.absA = abs(flagged.a);
    fprintf('Flagged along %s, grouped by b:\n',direction);
    disp(groupsummary(flagged,'b','max','relativeDeviation'))
    fprintf('Flagged along %s, grouped by rho:\n',direction);
    disp(groupsummary(flagged,'rho','max','relativeDeviation'))
    fprintf('Flagged along %s, grouped by |a|:\n',direction);
    disp(groupsummary(flagged,'absA','max','relativeDeviation'))
    figure
    scatter(flagged.a,flagged.b,25,flagged.relativeDeviation,'filled')
    set(gca,'YScale','log')
    colorbar
    grid on
    xlabel('a')
    ylabel('b')
    title(sprintf('Flagged samples along %s (all \\rho), color = relative deviation',direction))
end

function plotEigenvaluesVsRho(cube,geometries)
    figure
    nGeom = size(geometries,1);
    for k = 1:nGeom
        [~,j] = min(abs(cube.a-geometries(k,1)));
        [~,l] = min(abs(cube.b-geometries(k,2)));
        subplot(1,nGeom,k)
        semilogy(cube.rho,squeeze(cube.eig(:,j,l,:)),'-o','MarkerSize',3)
        grid on
        xlabel('\rho')
        ylabel('Mandel eigenvalues')
        title(sprintf('a = %.2f, b = %.2f',cube.a(j),cube.b(l)))
    end
end

function plotComponentMaps(cube,columns,rhoTarget)
    [~,i]  = min(abs(cube.rho-rhoTarget));
    [A,B]  = ndgrid(cube.a,cube.b);
    names  = columns(4:end);
    nComp  = numel(names);
    figure
    for k = 1:nComp+1
        subplot(2,ceil((nComp+1)/2),k)
        if k <= nComp
            Z = squeeze(cube.values(i,:,:,k));
            label = names(k);
        else
            Z = log10(squeeze(cube.eig(i,:,:,1)));
            label = "log_{10} \lambda_{min}";
        end
        surf(A,B,Z,'EdgeColor','none')
        view(2)
        set(gca,'YScale','log')
        axis tight
        colorbar
        xlabel('a')
        ylabel('b')
        title(sprintf('%s, \\rho = %.2f',label,cube.rho(i)))
    end
end