function report = checkLatticeNNDerivatives(problemNN,files,s,points,k)
    if nargin < 3 || isempty(s)
        s = latticeNNSettings();
    end
    if nargin < 2 || isempty(files)
        files = {s.data.testFileName};
    end
    if nargin < 4
        points = [];
    end
    if nargin < 5 || isempty(k)
        k = 1;
    end
    d = loadFiles(cellstr(files));
    X = d.data(:,s.data.xFeatures);
    names = cellstr(d.columns(s.data.yFeatures));
    report.files       = cellstr(files);
    report.consistency = jacobianConsistency(problemNN,X,s.parameterNames);
    report.data        = arrayfun(@(k) dataDerivativeErrors(problemNN,d,s,k,names),1:numel(s.parameterNames),'UniformOutput',false);
    printReport(report,s.parameterNames);
    if ~isempty(points)
        plotDerivative(problemNN,d,s,points,names,k);
    end
end

function d = loadFiles(files)
    parts = cellfun(@(f) load(f,'data','columns','rhoNominal'),files,'UniformOutput',false);
    parts = [parts{:}];
    d.data       = vertcat(parts.data);
    d.rhoNominal = vertcat(parts.rhoNominal);
    d.columns    = parts(1).columns;
end

function J = jacobianOf(problemNN,X,k)
    [~,dY] = problemNN.computeOutputValuesAndGradient(X);
    J = reshape(dY(k,:,:),size(dY,2),size(dY,3))';
end

function t = jacobianConsistency(problemNN,X,parameterNames)
    h   = 1e-6*(max(X)-min(X));
    err = zeros(numel(h),1);
    for k = 1:numel(h)
        Xp = X; Xp(:,k) = Xp(:,k) + h(k);
        Xm = X; Xm(:,k) = Xm(:,k) - h(k);
        fd = (problemNN.computeOutputValues(Xp) - problemNN.computeOutputValues(Xm))/(2*h(k));
        J  = jacobianOf(problemNN,X,k);
        err(k) = norm(fd-J,'fro')/max(norm(J,'fro'),eps);
    end
    t = table(err,'RowNames',parameterNames,'VariableNames',{'relativeDifference'});
end

function r = dataDerivativeErrors(problemNN,d,s,k,names)
    [rows,fd] = centralDifferences(d,s,k);
    J   = jacobianOf(problemNN,d.data(rows,s.data.xFeatures),k);
    err = J - fd;
    r.nPoints    = numel(rows);
    r.global     = norm(err,'fro')/max(norm(fd,'fro'),eps);
    r.components = table((vecnorm(err)./max(vecnorm(fd),eps))',mean(abs(err))',max(abs(err))', ...
        'RowNames',names,'VariableNames',{'relative','meanAbs','maxAbs'});
    r.bins       = binErrors(err,fd,d.data(rows,s.data.xFeatures),s.evaluation.bins);
end

function t = binErrors(err,fd,X,bins)
    parts = cell(numel(bins),1);
    for iB = 1:numel(bins)
        id      = discretize(bins(iB).map(X),bins(iB).edges);
        nBins   = numel(bins(iB).edges) - 1;
        lower   = bins(iB).edges(1:end-1)';
        upper   = bins(iB).edges(2:end)';
        nPoints = accumarray(id(~isnan(id)),1,[nBins 1]);
        relative = arrayfun(@(k) norm(err(id==k,:),'fro')/max(norm(fd(id==k,:),'fro'),eps),(1:nBins)');
        variable = repmat(string(bins(iB).name),nBins,1);
        parts{iB} = table(variable,lower,upper,nPoints,relative);
    end
    t = vertcat(parts{:});
end

function [rows,fd] = centralDifferences(d,s,k)
    X      = d.data(:,s.data.xFeatures);
    Y      = d.data(:,s.data.yFeatures);
    key    = X;
    isRho  = d.columns(s.data.xFeatures) == "rho";
    key(:,isRho) = repmat(d.rhoNominal,1,nnz(isRho));
    others = setdiff(1:size(X,2),k);
    [~,~,group] = unique(round(key(:,others),10),'rows');
    rows = {};
    fd   = {};
    for g = 1:max(group)
        idx = find(group == g);
        [x,order] = sort(X(idx,k));
        idx = idx(order);
        if numel(idx) < 3
            continue
        end
        hL = x(2:end-1) - x(1:end-2);
        hR = x(3:end)   - x(2:end-1);
        fL = Y(idx(1:end-2),:);
        f0 = Y(idx(2:end-1),:);
        fR = Y(idx(3:end),:);
        rows{end+1} = idx(2:end-1); %#ok<AGROW>
        fd{end+1}   = (hL.^2.*fR - hR.^2.*fL + (hR.^2-hL.^2).*f0)./(hL.*hR.*(hL+hR)); %#ok<AGROW>
    end
    rows = vertcat(rows{:});
    fd   = vertcat(fd{:});
end

function printReport(r,parameterNames)
    fprintf('\n%s\n',strjoin(r.files,', '));
    fprintf('Analytic Jacobian vs finite differences of the NN\n');
    disp(r.consistency);
    for k = 1:numel(r.data)
        fprintf('dC/d%s: NN vs central differences of the data (%d points), global relative error %.4e\n', ...
            parameterNames{k},r.data{k}.nPoints,r.data{k}.global);
        disp(r.data{k}.components);
        disp(r.data{k}.bins);
    end
end

function plotDerivative(problemNN,d,s,points,names,k)
    [rows,fd] = centralDifferences(d,s,k);
    X      = d.data(:,s.data.xFeatures);
    key    = X;
    isRho  = d.columns(s.data.xFeatures) == "rho";
    key(:,isRho) = repmat(d.rhoNominal,1,nnz(isRho));
    others = setdiff(1:size(X,2),k);
    available = unique(round(key(:,others),10),'rows');
    sweep  = linspace(min(X(:,k)),max(X(:,k)),400)';
    pName  = s.parameterNames{k};
    for iP = 1:size(points,1)
        [~,j] = min(vecnorm(available-points(iP,:),2,2));
        fixed = available(j,:);
        Xq    = zeros(numel(sweep),size(X,2));
        Xq(:,k)      = sweep;
        Xq(:,others) = repmat(fixed,numel(sweep),1);
        Jnn   = jacobianOf(problemNN,Xq,k);
        mine  = ismember(round(key(rows,others),10),fixed,'rows');
        figure
        for iC = 1:numel(names)
            subplot(2,3,iC)
            hold on
            plot(sweep,Jnn(:,iC),'-','LineWidth',1.5,'DisplayName','NN')
            plot(X(rows(mine),k),fd(mine,iC),'o','MarkerSize',5,'DisplayName','data (central differences)')
            grid on
            xlabel(pName)
            title("d" + names{iC} + "/d" + pName)
            if iC == 1
                legend('Location','best')
            end
        end
        sgtitle(strjoin(s.parameterNames(others)+" = "+string(fixed),', '))
    end
end