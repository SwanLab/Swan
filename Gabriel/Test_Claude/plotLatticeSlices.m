function plotLatticeSlices(p)
if nargin < 1 || isempty(p)
    p = latticeSlicesSettings();
end
d          = load(p.outputFile,'slices');
slices     = d.slices;
if p.mirror
    slices = arrayfun(@expandMirror,slices,'UniformOutput',false);
    slices = [slices{:}];
end
components = cell2mat(arrayfun(@(name) char(name) - '0',p.components(:),'UniformOutput',false));
components = components(:,2:end);
[factors,labels] = latticeNormalization(slices(1).Csolid,components,p.componentLabels,p.normalization);
values     = arrayfun(@(sl) extractComponents(sl.C,components)./reshape(factors,1,1,[]),slices,'UniformOutput',false);
limits     = commonLimits(values);
for iS = 1:numel(slices)
    sl = slices(iS);
    [A,B] = ndgrid(sl.a,sl.b);
    figure('Color','w')
    tiledlayout(2,ceil(numel(p.components)/2),'TileSpacing','compact','Padding','compact');
    for iC = 1:numel(p.components)
        ax = nexttile;
        surf(ax,B,A,values{iS}(:,:,iC),'EdgeColor',[0.3 0.3 0.3],'EdgeAlpha',0.3);
        set(ax,'XScale',p.bScale);
        xlim(ax,[min(sl.b) max(sl.b)]);
        ylim(ax,[min(sl.a) max(sl.a)]);
        zlim(ax,limits(iC,:));
        clim(ax,limits(iC,:));
        colorbar(ax);
        view(ax,-35,30);
        xlabel(ax,'b');
        ylabel(ax,'a');
        title(ax,labels(iC));
        grid(ax,'on');
    end
    sgtitle(sprintf('\\rho = %g (medido %.3f a %.3f), \\xi = %g',sl.rhoNominal,min(sl.rho(:)),max(sl.rho(:)),sl.xi));
end
end

function sl = expandMirror(sl)
mirror = CellTransformation(sl.settings.transformation).getSymmetry('mirrorA');
positive = sl.a > 0;
sl.a   = [-flip(sl.a(positive)),sl.a];
sl.C   = cat(5,flip(mirror.mapTensor(sl.C(:,:,:,:,positive,:)),5),sl.C);
sl.rho = [flip(sl.rho(positive,:),1);sl.rho];
end

function V = extractComponents(C,components)
V = zeros(size(C,5),size(C,6),size(components,1));
for iC = 1:size(components,1)
    c = num2cell(components(iC,:));
    V(:,:,iC) = squeeze(C(c{:},:,:));
end
end

function limits = commonLimits(values)
lower  = min(cell2mat(cellfun(@(V) reshape(min(V,[],[1 2]),[],1),values,'UniformOutput',false)),[],2);
upper  = max(cell2mat(cellfun(@(V) reshape(max(V,[],[1 2]),[],1),values,'UniformOutput',false)),[],2);
pad    = max(upper-lower,eps)*0.02;
limits = [lower-pad,upper+pad];
end