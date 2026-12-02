function training = buildTrainingSet(files,aMax,outputFile)
if nargin < 1 || isempty(files)
    files = {fullfile('latticeDataset','dataset.mat'),fullfile('latticeDatasetEdge','dataset.mat')};
end
if nargin < 2 || isempty(aMax)
    aMax = 0.75;
end
if nargin < 3 || isempty(outputFile)
    outputFile = 'trainingSet.mat';
end
parts = cellfun(@loadDataset,files,'UniformOutput',false);
parts = [parts{:}];
data       = vertcat(parts.data);
tensors    = cat(5,parts.tensors);
rhoNominal = vertcat(parts.rhoNominal);
source     = vertcat(parts.source);
keep       = abs(data(:,2)) <= aMax + 1e-9;
key        = round([rhoNominal(keep),data(keep,2:3)],10);
index      = find(keep);
[~,first]  = unique(key,'rows','stable');
index      = index(first);
[~,order]  = sortrows([data(index,2:3),rhoNominal(index)]);
index      = index(order);
training.data       = data(index,:);
training.columns    = parts(1).columns;
training.tensors    = tensors(:,:,:,:,index);
training.rhoNominal = rhoNominal(index);
training.source     = source(index);
training.aMax       = aMax;
training.files      = files;
training.settings   = parts(1).settings;
save(outputFile,'-struct','training');
fprintf('Training set: %d samples, %d values of a in [%.3f, %.3f], %d of b, %d of rho -> %s\n', ...
    numel(index),numel(unique(training.data(:,2))),min(training.data(:,2)),max(training.data(:,2)), ...
    numel(unique(training.data(:,3))),numel(unique(training.rhoNominal)),outputFile);
end

function d = loadDataset(file)
if ~isfile(file)
    error('buildTrainingSet:MissingFile','Dataset not found: %s',file);
end
d = load(file,'data','columns','tensors','rhoNominal','source','settings');
end