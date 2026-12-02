function report = checkLatticeSPD(model,file,s,nPoints)
if nargin < 4 || isempty(nPoints)
    nPoints = [101 41 41];
end
d      = load(file,'data','columns');
X      = d.data(:,s.data.xFeatures);
A      = mandelMap(d.columns(s.data.yFeatures));
grids  = arrayfun(@(k) linspace(min(X(:,k)),max(X(:,k)),nPoints(k)),1:size(X,2),'UniformOutput',false);
G      = cell(1,numel(grids));
[G{:}] = ndgrid(grids{:});
Xq     = cell2mat(cellfun(@(g) g(:),G,'UniformOutput',false));
lambda = minEigenvalue(model.computeOutputValues(Xq),A);
scale  = max(maxEigenvalue(d.data(:,s.data.yFeatures),A));
report.grids       = grids;
report.points      = Xq;
report.minEig      = lambda;
report.scale       = scale;
report.nNegative   = nnz(lambda < 0);
report.minByRho    = accumarray(findGroup(Xq(:,1)),lambda,[],@min);
report.dataMinEig  = min(minEigenvalue(d.data(d.data(:,1) > 0,s.data.yFeatures),A));
printReport(report,s.parameterNames);
plotReport(report,s.parameterNames);
end

function lambda = minEigenvalue(Y,A)
M      = reshape(A*Y',sqrt(size(A,1)),sqrt(size(A,1)),[]);
lambda = arrayfun(@(i) min(eig(M(:,:,i))),(1:size(M,3))');
end

function lambda = maxEigenvalue(Y,A)
M      = reshape(A*Y',sqrt(size(A,1)),sqrt(size(A,1)),[]);
lambda = arrayfun(@(i) max(eig(M(:,:,i))),(1:size(M,3))');
end

function id = findGroup(x)
[~,~,id] = unique(x);
end

function printReport(r,parameterNames)
fprintf('\nSPD check on %d points (%s)\n',numel(r.minEig),strjoin(parameterNames,' x '));
fprintf('Largest eigenvalue in the data: %.4e\n',r.scale);
fprintf('Smallest eigenvalue in the data (rho > 0): %.4e\n',r.dataMinEig);
fprintf('Points with min eigenvalue < 0: %d (%.2f%%)\n',r.nNegative,100*r.nNegative/numel(r.minEig));
[~,order] = sort(r.minEig);
worst = order(1:min(10,numel(order)));
t = array2table([r.points(worst,:),r.minEig(worst),r.minEig(worst)/r.scale], ...
    'VariableNames',[parameterNames,{'minEig','minEigRelative'}]);
disp(t);
end

function plotReport(r,parameterNames)
figure
plot(r.grids{1},r.minByRho/r.scale,'-o','MarkerSize',3)
hold on
yline(0,'k--')
grid on
xlabel(parameterNames{1})
ylabel('min eigenvalue / largest eigenvalue')
title('Smallest eigenvalue of C (Mandel) over the other parameters')
end