function plotSidesNNDerivatives(surrogate,datasetFile,a0,m2Values,nPoints)
if nargin < 2 || isempty(datasetFile)
    datasetFile = fullfile('latticeSidesDataset','dataset.mat');
end
if nargin < 3 || isempty(a0)
    a0 = 0;
end
if nargin < 4 || isempty(m2Values)
    m2Values = [0.2,0.5,0.8];
end
if nargin < 5 || isempty(nPoints)
    nPoints = 200;
end
d       = load(datasetFile);
names   = cellstr(d.columns(5:end));
inputs  = {'m_1','m_2','a'};
m1Grid  = unique(d.data(:,1));
m2Grid  = unique(d.data(:,2));
aGrid   = unique(d.data(:,3));
[~,i1]  = ismember(d.data(:,1),m1Grid);
[~,i2]  = ismember(d.data(:,2),m2Grid);
[~,iA]  = ismember(d.data(:,3),aGrid);
sz      = [numel(m1Grid),numel(m2Grid),numel(aGrid)];
[~,kA]  = min(abs(aGrid-a0));
a       = aGrid(kA);
m1      = linspace(min(m1Grid),max(m1Grid),nPoints)';
fd      = cell(numel(names),3);
for iC = 1:numel(names)
    C = accumarray([i1,i2,iA],d.data(:,4+iC),sz);
    [fd{iC,2},fd{iC,1},fd{iC,3}] = gradient(C,m2Grid,m1Grid,aGrid);
end
for iG = 1:numel(m2Values)
    [~,k2]  = min(abs(m2Grid-m2Values(iG)));
    m2      = m2Grid(k2);
    X       = [m1,m2*ones(nPoints,1),a*ones(nPoints,1)];
    [~,dY]  = surrogate.computeOutputValuesAndGradient(X);
    for iV = 1:3
        figure
        for iC = 1:numel(names)
            subplot(2,3,iC)
            hold on
            plot(m1,squeeze(dY(iV,iC,:)),'-','LineWidth',1.5,'DisplayName','NN')
            plot(m1Grid,squeeze(fd{iC,iV}(:,k2,kA)),'o','MarkerSize',5,'DisplayName','FD dataset')
            grid on
            xlabel('m_1')
            title(sprintf('\\partial %s / \\partial %s',names{iC},inputs{iV}))
            if iC == 1
                legend('Location','best')
            end
        end
        sgtitle(sprintf('a = %g,  m_2 = %.3f',a,m2))
    end
end
end