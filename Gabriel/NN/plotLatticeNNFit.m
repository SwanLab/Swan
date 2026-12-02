function plotLatticeNNFit(problemNN,geometries,s,nPoints)
if nargin < 3 || isempty(s)
    s = latticeNNSettings();
end
if nargin < 4 || isempty(nPoints)
    nPoints = 200;
end
sets = {s.data.trainFileName,'train','o'; s.data.testFileName,'test','s'};
data = cellfun(@(f) load(f),sets(:,1),'UniformOutput',false);
names = cellstr(data{1}.columns(s.data.yFeatures));
stacked = cell2mat(cellfun(@(d) d.data,data,'UniformOutput',false));
iRho    = s.data.xFeatures(1);
iGeom   = s.data.xFeatures(2:end);
available = unique(stacked(:,iGeom),'rows');
rho = linspace(0,1,nPoints)';
for iG = 1:size(geometries,1)
    [~,k] = min(vecnorm(available-geometries(iG,:),2,2));
    g     = available(k,:);
    Ynn   = problemNN.computeOutputValues([rho,repmat(g,nPoints,1)]);
    figure
    for iC = 1:numel(names)
        subplot(2,3,iC)
        hold on
        plot(rho,Ynn(:,iC),'-','LineWidth',1.5,'DisplayName','NN')
        for iS = 1:size(sets,1)
            d    = data{iS}.data;
            rows = ismember(round(d(:,iGeom),10),round(g,10),'rows');
            plot(d(rows,iRho),d(rows,s.data.yFeatures(iC)),sets{iS,3},'MarkerSize',5,'DisplayName',sets{iS,2})
        end
        grid on
        xlabel('\rho')
        title(names{iC})
        if iC == 1
            legend('Location','best')
        end
    end
    sgtitle(strjoin(s.parameterNames(2:end)+" = "+string(g),', '))
end
end