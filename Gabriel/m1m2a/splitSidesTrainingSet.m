function split = splitSidesTrainingSet(file,testFraction,seed,prefix)
if nargin < 1 || isempty(file)
    file = fullfile('latticeSidesDataset','dataset.mat');
end
if nargin < 2 || isempty(testFraction)
    testFraction = 0.15;
end
if nargin < 3 || isempty(seed)
    seed = 1;
end
if nargin < 4 || isempty(prefix)
    prefix = 'latticeSides';
end
d  = load(file);
m1 = d.data(:,d.columns == "m1");
m2 = d.data(:,d.columns == "m2");
a  = d.data(:,d.columns == "a");
orbitKey = round([max(m1,m2),min(m1,m2),abs(a)],10);
[orbits,~,orbitId] = unique(orbitKey,'rows');
isInterior = orbits(:,1) < max(orbits(:,1)) & orbits(:,2) > 0 & orbits(:,3) < max(orbits(:,3));
candidates = find(isInterior);
nTest      = round(testFraction*size(orbits,1));
rng(seed);
testOrbits = candidates(randperm(numel(candidates),nTest));
isTest     = ismember(orbitId,testOrbits);
split.trainFile      = [prefix,'Train.mat'];
split.testFile       = [prefix,'Test.mat'];
split.testGeometries = orbits(testOrbits,:);
split.nTrain         = nnz(~isTest);
split.nTest          = nnz(isTest);
saveSubset(d,~isTest,split.trainFile);
saveSubset(d,isTest,split.testFile);
fprintf('%d geometries (max m, min m, |a|): %d for test, %d for training\n',size(orbits,1),nTest,size(orbits,1)-nTest);
fprintf('Samples: %d train -> %s, %d test -> %s\n',split.nTrain,split.trainFile,split.nTest,split.testFile);
end

function saveSubset(d,keep,file)
subset.data       = d.data(keep,:);
subset.columns    = d.columns;
subset.rhoNominal = d.rhoNominal(keep);
subset.xi         = d.xi(keep);
subset.tensors    = d.tensors(:,:,:,:,keep);
subset.source     = d.source(keep);
subset.settings   = d.settings;
save(file,'-struct','subset');
end