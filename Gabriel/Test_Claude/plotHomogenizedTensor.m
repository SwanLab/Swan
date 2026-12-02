function plotHomogenizedTensor(file,geometry,rhoValues)
if nargin < 1 || isempty(file)
    file = fullfile('latticeDataset','dataset.mat');
end
if nargin < 2 || isempty(geometry)
    geometry = [0 1; 0.5 1; 0.5 2; 0.74 2];
end
if nargin < 3 || isempty(rhoValues)
    rhoValues = [0.2 0.4 0.6 0.8];
end
d        = load(file);
aGrid    = unique(d.data(:,2));
bGrid    = unique(d.data(:,3));
rhoGrid  = unique(d.rhoNominal);
geometry = snapToGrid(geometry,aGrid,bGrid);
rhoPlot  = snapValues(rhoValues,rhoGrid);
plotComponentsVsRho(d,geometry,rhoGrid);
plotDirectionalStiffness(d,geometry,rhoPlot);
end

function g = snapToGrid(g,aGrid,bGrid)
for k = 1:size(g,1)
    g(k,1) = snapValues(g(k,1),aGrid);
    g(k,2) = snapValues(g(k,2),bGrid);
end
end

function v = snapValues(v,grid)
for k = 1:numel(v)
    [~,i] = min(abs(grid-v(k)));
    v(k) = grid(i);
end
end

function M = mandelAt(d,a,b,rho)
k = find(d.data(:,2) == a & d.data(:,3) == b & d.rhoNominal == rho,1);
M = toMandel(d.tensors(:,:,:,:,k));
end

function plotComponentsVsRho(d,geometry,rhoGrid)
entries = [1 1; 2 2; 1 2; 3 3; 1 3; 2 3];
names   = {'C_{1111}','C_{2222}','C_{1122}','2 C_{1212}','\surd2 C_{1112}','\surd2 C_{2212}'};
labels  = compose('a = %.2f, b = %.2f',geometry(:,1),geometry(:,2));
figure('Color','w')
tiledlayout(2,3,'TileSpacing','compact','Padding','compact')
for k = 1:size(entries,1)
    nexttile
    hold on
    for g = 1:size(geometry,1)
        values = arrayfun(@(r) pick(mandelAt(d,geometry(g,1),geometry(g,2),r),entries(k,:)),rhoGrid);
        plot(rhoGrid,values,'-o','MarkerSize',3)
    end
    grid on
    xlabel('\rho')
    title(names{k})
    if k == 1
        legend(labels,'Location','northwest')
    end
end
end

function v = pick(M,entry)
v = M(entry(1),entry(2));
end

function plotDirectionalStiffness(d,geometry,rhoPlot)
theta  = linspace(0,2*pi,361);
s      = [cos(theta).^2; sin(theta).^2; sqrt(2)*cos(theta).*sin(theta)];
labels = compose('\\rho = %.2f',rhoPlot(:));
figure('Color','w')
t = tiledlayout(1,size(geometry,1),'TileSpacing','compact','Padding','compact');
title(t,'Specific directional Young modulus E(\theta) / \rho')
for g = 1:size(geometry,1)
    ax = polaraxes(t);
    ax.Layout.Tile = g;
    hold(ax,'on')
    for r = rhoPlot(:)'
        M = mandelAt(d,geometry(g,1),geometry(g,2),r);
        E = 1./sum(s.*(M\s),1);
        polarplot(ax,theta,E/r,'LineWidth',1.2)
    end
    title(ax,sprintf('a = %.2f, b = %.2f',geometry(g,1),geometry(g,2)))
    if g == 1
        legend(ax,labels,'Location','southoutside')
    end
end
end