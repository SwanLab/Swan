function plotXiNNFit(surrogate,aValues,s,nPoints)
if nargin < 2 || isempty(aValues)
    aValues = [0,0.4,0.8];
end
if nargin < 3 || isempty(s)
    s = latticeXiNNSettings();
end
if nargin < 4 || isempty(nPoints)
    nPoints = 200;
end
sets    = {s.reference.trainFileName,'train','o'; s.reference.testFileName,'test','s'};
data    = cellfun(@(f) load(f),sets(:,1),'UniformOutput',false);
names   = cellstr(data{1}.columns(s.data.yFeatures));
stacked = cell2mat(cellfun(@(d) d.data,data,'UniformOutput',false));
iA      = s.data.xFeatures(1);
iXi     = s.data.xFeatures(2);
available = unique(stacked(:,iA));
xi        = linspace(min(stacked(:,iXi)),max(stacked(:,iXi)),nPoints)';
for iG = 1:numel(aValues)
    [~,k] = min(abs(available-aValues(iG)));
    a     = available(k);
    Ynn   = surrogate.computeOutputValues([a*ones(nPoints,1),xi]);
    figure
    for iC = 1:numel(names)
        subplot(2,3,iC)
        hold on
        plot(xi,Ynn(:,iC),'-','LineWidth',1.5,'DisplayName','NN')
        for iS = 1:size(sets,1)
            d    = data{iS}.data;
            rows = abs(d(:,iA)-a) < 1e-10;
            plot(d(rows,iXi),d(rows,s.data.yFeatures(iC)),sets{iS,3},'MarkerSize',5,'DisplayName',sets{iS,2})
        end
        grid on
        xlabel('\xi')
        title(names{iC})
        if iC == 1
            legend('Location','best')
        end
    end
    sgtitle(sprintf('a = %g',a))
end
end