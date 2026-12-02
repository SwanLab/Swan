function plotLatticeRotation(p)
if nargin < 1 || isempty(p)
    p = latticeRotationSettings();
end
d          = load(p.outputFile,'rotations');
components = componentIndices(p.components);
[factors,labels] = latticeNormalization(d.rotations(1).Csolid,components,p.componentLabels,p.normalization);
figure('Color','w')
tiledlayout(2,ceil(numel(p.components)/2),'TileSpacing','compact','Padding','compact');
for iC = 1:numel(p.components)
    ax = nexttile;
    hold(ax,'on');
    c = num2cell(components(iC,:));
    for r = d.rotations
        plot(ax,rad2deg(r.theta),squeeze(r.C(c{:},:))/factors(iC),'LineWidth',1.8,'DisplayName',sprintf('\\xi = %g',r.xi));
    end
    xlim(ax,rad2deg([min(p.theta) max(p.theta)]));
    xticks(ax,0:45:180);
    xlabel(ax,'\theta (graus)');
    title(ax,labels(iC));
    grid(ax,'on');
    box(ax,'on');
    if iC == 1
        legend(ax,'Location','best');
    end
end
sgtitle(sprintf('Microestrutura girada por \\theta, \\rho = %g, a = %g, b = %g',d.rotations(1).rhoNominal,d.rotations(1).params));
end

function components = componentIndices(names)
components = cell2mat(arrayfun(@(name) char(name) - '0',names(:),'UniformOutput',false));
components = components(:,2:end);
end