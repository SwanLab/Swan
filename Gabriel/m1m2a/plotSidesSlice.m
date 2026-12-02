function plotSidesSlice(file,a0,normalization)
if nargin < 1 || isempty(file)
    file = fullfile('latticeSidesDataset','dataset.mat');
end
if nargin < 2 || isempty(a0)
    a0 = 0;
end
if nargin < 3 || isempty(normalization)
    normalization = 'solid';
end
d          = load(file);
names      = d.columns(5:end);
components = cell2mat(arrayfun(@(n) double(char(extractAfter(n,'C')))-48,names(:),'UniformOutput',false));
aValues    = unique(d.data(:,3));
[~,k]      = min(abs(aValues-a0));
a          = aValues(k);
rows       = abs(d.data(:,3)-a) < 1e-10;
solid      = find(d.rhoNominal == 1 & abs(d.data(:,3)) < 1e-10,1);
Csolid     = d.tensors(:,:,:,:,solid);
[factors,labels] = latticeNormalization(Csolid,components,names,normalization);
m1 = unique(d.data(rows,1));
m2 = unique(d.data(rows,2));
[~,i1] = ismember(d.data(rows,1),m1);
[~,i2] = ismember(d.data(rows,2),m2);
[M1,M2] = ndgrid(m1,m2);
figure
for iC = 1:numel(names)
    C = accumarray([i1,i2],d.data(rows,4+iC),[numel(m1),numel(m2)])/factors(iC);
    subplot(2,3,iC)
    surf(M1,M2,C)
    shading interp
    colorbar
    xlabel('m_1')
    ylabel('m_2')
    zlabel(labels(iC))
    title(labels(iC))
    axis tight
end
sgtitle(sprintf('C^h(m_1,m_2) at a = %g',a))
end