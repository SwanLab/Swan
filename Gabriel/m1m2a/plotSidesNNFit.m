function plotSidesNNFit(surrogate,a0,m2Values,s,nPoints)
if nargin < 2 || isempty(a0)
    a0 = 0;
end
if nargin < 3 || isempty(m2Values)
    m2Values = [0.2,0.5,0.8];
end
if nargin < 4 || isempty(s)
    s = latticeSidesNNSettings();
end
if nargin < 5 || isempty(nPoints)
    nPoints = 200;
end
sets    = {s.reference.trainFileName,'train','o'; s.reference.testFileName,'test','s'};
data    = cellfun(@(f) load(f),sets(:,1),'UniformOutput',false);
names   = cellstr(data{1}.columns(s.data.yFeatures));
stacked = cell2mat(cellfun(@(d) d.data,data,'UniformOutput',false));
iM1     = s.data.xFeatures(1);
iM2     = s.data.xFeatures(2);
iA      = s.data.xFeatures(3);
[~,k]   = min(abs(unique(stacked(:,iA))-a0));
aGrid   = unique(stacked(:,iA));
a       = aGrid(k);
m2Grid  = unique(stacked(:,iM2));
m1      = linspace(min(stacked(:,iM1)),max(stacked(:,iM1)),nPoints)';
for iG = 1:numel(m2Values)
    [~,k] = min(abs(m2Grid-m2Values(iG)));
    m2    = m2Grid(k);
    Ynn   = surrogate.computeOutputValues([m1,m2*ones(nPoints,1),a*ones(nPoints,1)]);
    figure
    for iC = 1:numel(names)
        subplot(2,3,iC)
        hold on
        plot(m1,Ynn(:,iC),'-','LineWidth',1.5,'DisplayName','NN')
        for iS = 1:size(sets,1)
            d    = data{iS}.data;
            rows = abs(d(:,iA)-a) < 1e-10 & abs(d(:,iM2)-m2) < 1e-10;
            plot(d(rows,iM1),d(rows,s.data.yFeatures(iC)),sets{iS,3},'MarkerSize',5,'DisplayName',sets{iS,2})
        end
        grid on
        xlabel('m_1')
        title(names{iC})
        if iC == 1
            legend('Location','best')
        end
    end
    sgtitle(sprintf('a = %g,  m_2 = %.3f',a,m2))
end
end