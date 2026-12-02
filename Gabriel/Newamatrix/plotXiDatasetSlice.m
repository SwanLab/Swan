function plotXiDatasetSlice(file,rho0,normalization)
if nargin < 1 || isempty(file)
    file = fullfile('latticeShearDataset','dataset.mat');
end
if nargin < 2 || isempty(rho0)
    rho0 = 0.8;
end
if nargin < 3 || isempty(normalization)
    normalization = 'solid';
end
d          = load(file);
names      = d.columns(4:end);
components = cell2mat(arrayfun(@(n) double(char(extractAfter(n,'C')))-48,names(:),'UniformOutput',false));
rhoValues  = unique(d.rhoNominal);
[~,k]      = min(abs(rhoValues-rho0));
rho        = rhoValues(k);
rows       = d.rhoNominal == rho;
solid      = find(d.rhoNominal == 1 & d.data(:,2) == 0,1);
Csolid     = d.tensors(:,:,:,:,solid);
[factors,labels] = latticeNormalization(Csolid,components,names,normalization);
a      = unique(d.data(rows,2));
t      = unique(d.t(rows));
[~,iA] = ismember(d.data(rows,2),a);
[~,iT] = ismember(d.t(rows),t);
Xi     = accumarray([iA,iT],d.data(rows,3),[numel(a),numel(t)]);
A      = repmat(a(:),1,numel(t));
figure
for iC = 1:numel(names)
    C = accumarray([iA,iT],d.data(rows,3+iC),[numel(a),numel(t)])/factors(iC);
    subplot(2,3,iC)
    surf(Xi,A,C)
    shading interp
    colorbar
    xlabel('\xi')
    ylabel('a')
    title(labels(iC))
    axis tight
end
sgtitle(sprintf('C^h(a,\\xi) at \\rho = %g',rho))
end