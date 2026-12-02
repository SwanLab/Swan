function plotXiSlice(file,normalization)
if nargin < 1 || isempty(file)
    file = fullfile('latticeXiRho08','dataset.mat');
end
if nargin < 2 || isempty(normalization)
    normalization = 'solid';
end
components = [1 1 1 1; 2 2 2 2; 1 1 2 2; 1 2 1 2];
names      = ["C1111","C2222","C1122","C1212"];
labels     = ["C_{11}","C_{22}","C_{12}","C_{33}"];
d          = load(file);
rho        = unique(d.rhoNominal);
a          = unique(d.data(:,2));
t          = unique(d.t);
if numel(rho) ~= 1
    error('plotXiSlice:SeveralRho','The dataset has %d values of rho; this plot needs one.',numel(rho));
end
generator        = XiLatticeDatasetGenerator(d.settings);
Csolid           = generator.computeHomogenizationAtScale(0,[0,0.5]);
[factors,ylabels] = latticeNormalization(Csolid,components,labels,normalization);
[~,iA] = ismember(d.data(:,2),a);
[~,iT] = ismember(d.t,t);
Xi     = accumarray([iA,iT],d.data(:,3),[numel(a),numel(t)]);
A      = repmat(a(:),1,numel(t));
figure
for k = 1:numel(names)
    column = find(d.columns == names(k));
    C      = accumarray([iA,iT],d.data(:,column),[numel(a),numel(t)])/factors(k);
    subplot(2,2,k)
    surf(Xi,A,C)
    shading interp
    colorbar
    xlabel('\xi')
    ylabel('a')
    zlabel(ylabels(k))
    title(ylabels(k))
    axis tight
end
sgtitle(sprintf('C^h(a,\\xi) at \\rho = %g',rho))
end