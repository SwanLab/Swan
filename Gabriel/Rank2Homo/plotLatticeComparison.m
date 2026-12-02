function plotLatticeComparison(pRotation,pSlices)
if nargin < 1 || isempty(pRotation)
    pRotation = latticeRotationSettings();
end
if nargin < 2 || isempty(pSlices)
    pSlices = latticeSlicesSettings();
end
dr         = load(pRotation.outputFile,'rotations');
ds         = load(pSlices.outputFile,'slices');
rotations  = dr.rotations;
slices     = ds.slices;
components = componentIndices(pRotation.components);
[factors,labels] = latticeNormalization(rotations(1).Csolid,components,pRotation.componentLabels,pRotation.normalization);
xiValues   = intersect(round([rotations.xi],12),round([slices.xi],12));
figure('Color','w')
tiledlayout(2,ceil(numel(pRotation.components)/2),'TileSpacing','compact','Padding','compact');
for iC = 1:numel(pRotation.components)
    ax = nexttile;
    hold(ax,'on');
    c = num2cell(components(iC,:));
    for k = 1:numel(xiValues)
        r  = rotations(abs([rotations.xi]-xiValues(k)) < 1e-12);
        sl = slices(abs([slices.xi]-xiValues(k)) < 1e-12);
        Cab   = withMirror(sl);
        vTh   = squeeze(r.C(c{:},:))/factors(iC);
        vAb   = reshape(Cab(c{:},:,:),[],1)/factors(iC);
        drawRange(ax,k-0.15,vTh,'\theta',[0.85 0.33 0.10],k == 1);
        drawRange(ax,k+0.15,vAb,'(a, b)',[0 0.45 0.74],k == 1);
        plot(ax,[k-0.3 k+0.3],r.C0(c{:})/factors(iC)*[1 1],'k:','HandleVisibility',onOff(k == 1),'DisplayName','a = 0, b = 1, \theta = 0');
    end
    xlim(ax,[0.4 numel(xiValues)+0.6]);
    xticks(ax,1:numel(xiValues));
    xticklabels(ax,"\xi = " + string(xiValues));
    title(ax,labels(iC));
    grid(ax,'on');
    box(ax,'on');
    if iC == 1
        legend(ax,'Location','best');
    end
end
sgtitle(sprintf('Faixa de cada componente: rotação \\theta contra (a, b), \\rho = %g',rotations(1).rhoNominal));
end

function C = withMirror(sl)
mirror = CellTransformation(sl.settings.transformation).getSymmetry('mirrorA');
C = cat(5,sl.C,mirror.mapTensor(sl.C));
end

function drawRange(ax,x,v,name,color,showLegend)
plot(ax,[x x],[min(v) max(v)],'-','Color',color,'LineWidth',6,'DisplayName',name,'HandleVisibility',onOff(showLegend));
end

function s = onOff(flag)
s = 'off';
if flag
    s = 'on';
end
end

function components = componentIndices(names)
components = cell2mat(arrayfun(@(name) char(name) - '0',names(:),'UniformOutput',false));
components = components(:,2:end);
end