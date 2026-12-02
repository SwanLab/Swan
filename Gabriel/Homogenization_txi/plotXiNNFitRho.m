function plotXiNNFitRho(surrogate,geometries,s,nPoints)
if nargin < 2 || isempty(geometries)
    geometries = [0 0.5; 0 1; 0.5 0.5; 0.5 0.8; 0.8 0.5];
end
if nargin < 3 || isempty(s)
    s = latticeXiFullNNSettings();
end
if nargin < 4 || isempty(nPoints)
    nPoints = 200;
end
sets    = {s.reference.trainFileName,'train','o'; s.reference.testFileName,'test','s'};
data    = cellfun(@(f) load(f),sets(:,1),'UniformOutput',false);
names   = cellstr(data{1}.columns(s.data.yFeatures));
mU      = data{1}.settings.hole.mU;
iRho    = s.data.xFeatures(1);
iA      = s.data.xFeatures(2);
iXi     = s.data.xFeatures(3);
stacked = cell2mat(cellfun(@(d) [d.data(:,iA),d.t],data,'UniformOutput',false));
available = unique(round(stacked,10),'rows');
rho = linspace(0,1,nPoints)';
for iG = 1:size(geometries,1)
    [~,k] = min(vecnorm(available-geometries(iG,:),2,2));
    a     = available(k,1);
    t     = available(k,2);
    [xiMin,xiMax] = XiLatticeDatasetGenerator.computeXiBounds(sqrt(1-rho),mU);
    xi    = xiMin + t*(xiMax-xiMin);
    Ynn   = surrogate.computeOutputValues([rho,a*ones(nPoints,1),xi]);
    figure
    for iC = 1:numel(names)
        subplot(2,3,iC)
        hold on
        plot(rho,Ynn(:,iC),'-','LineWidth',1.5,'DisplayName','NN')
        for iS = 1:size(sets,1)
            d    = data{iS};
            rows = abs(d.data(:,iA)-a) < 1e-10 & abs(d.t-t) < 1e-10;
            plot(d.data(rows,iRho),d.data(rows,s.data.yFeatures(iC)),sets{iS,3},'MarkerSize',5,'DisplayName',sets{iS,2})
        end
        grid on
        xlabel('\rho')
        title(names{iC})
        if iC == 1
            legend('Location','best')
        end
    end
    sgtitle(sprintf('a = %g, t = %.3f (\\xi from \\xi_{min}(\\rho) to \\xi_{max}(\\rho))',a,t))
end
end