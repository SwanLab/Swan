function result = probeDatasetLine(rho,aValues,bValues,divUnits,datasetFile)
if nargin < 5 || isempty(datasetFile)
    datasetFile = fullfile('latticeDataset','dataset.mat');
end
params = buildLine(aValues,bValues);
nPts   = size(params,1);
nDiv   = numel(divUnits);
mandel = nan(nDiv,nPts,3,3);
divs   = strings(nDiv,nPts);
for i = 1:nDiv
    s = latticeSettings();
    s.mesh.divUnit = divUnits(i);
    g      = LatticeDatasetGenerator(s);
    scales = g.computeScales(rho);
    for j = 1:nPts
        tStart = tic;
        mandel(i,j,:,:) = reshape(toMandel(g.computeHomogenizationAtScale(scales,params(j,:))),[1 1 3 3]);
        divs(i,j) = string(mat2str(g.computeDivisions(params(j,:))));
        fprintf('divUnit %4d | a %.4f | b %.4f | divisions %-12s | %6.1f s\n', ...
            divUnits(i),params(j,1),params(j,2),divs(i,j),toc(tStart));
    end
end
reference = readDataset(datasetFile,rho,params);
result    = struct('rho',rho,'params',params,'divUnits',divUnits,'mandel',mandel,'divisions',divs,'dataset',reference);
plotLine(result,aValues,bValues);
end

function params = buildLine(aValues,bValues)
[A,B]  = ndgrid(aValues(:),bValues(:));
params = [A(:),B(:)];
end

function reference = readDataset(file,rho,params)
reference = nan(size(params,1),3,3);
if ~isfile(file)
    return
end
d = load(file);
for j = 1:size(params,1)
    k = find(abs(d.rhoNominal-rho) < 1e-12 & abs(d.data(:,2)-params(j,1)) < 1e-12 & abs(d.data(:,3)-params(j,2)) < 1e-12,1);
    if ~isempty(k)
        reference(j,:,:) = reshape(toMandel(d.tensors(:,:,:,:,k)),[1 3 3]);
    end
end
end

function plotLine(result,aValues,bValues)
if numel(bValues) > 1
    x = result.params(:,2);
    xName = 'b';
else
    x = result.params(:,1);
    xName = 'a';
end
entries = [1 1; 1 2; 1 3; 2 2; 2 3; 3 3];
names   = {'C_{1111}','C_{1122}','\surd2 C_{1112}','C_{2222}','\surd2 C_{2212}','2 C_{1212}'};
figure
for k = 1:size(entries,1)
    subplot(2,3,k)
    hold on
    for i = 1:numel(result.divUnits)
        plot(x,result.mandel(i,:,entries(k,1),entries(k,2)),'-o','MarkerSize',4, ...
            'DisplayName',sprintf('divUnit %d',result.divUnits(i)))
    end
    plot(x,result.dataset(:,entries(k,1),entries(k,2)),'kx','MarkerSize',9,'LineWidth',1.5,'DisplayName','dataset')
    grid on
    xlabel(xName)
    title(sprintf('%s, \\rho = %.3f',names{k},result.rho))
    if k == 1
        legend('Location','best')
    end
end
end