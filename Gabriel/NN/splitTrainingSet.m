function split = splitTrainingSet(file,testFraction,seed,prefix)
if nargin < 1 || isempty(file)
    file = 'trainingSet.mat';
end
if nargin < 2 || isempty(testFraction)
    testFraction = 0.15;
end
if nargin < 3 || isempty(seed)
    seed = 1;
end
if nargin < 4 || isempty(prefix)
    prefix = 'lattice';
end
d        = load(file);
orbitKey = round([abs(d.data(:,2)),max(d.data(:,3),1./d.data(:,3))],10);
[orbits,~,orbitId] = unique(orbitKey,'rows');
isInterior = orbits(:,1) < max(orbits(:,1)) & orbits(:,2) < max(orbits(:,2));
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
fprintf('%d geometries (|a|, b>=1): %d for test, %d for training\n',size(orbits,1),nTest,size(orbits,1)-nTest);
fprintf('Samples: %d train -> %s, %d test -> %s\n',split.nTrain,split.trainFile,split.nTest,split.testFile);
end

function saveSubset(d,keep,file)
subset.data       = d.data(keep,:);
subset.columns    = d.columns;
subset.tensors    = d.tensors(:,:,:,:,keep);
subset.rhoNominal = d.rhoNominal(keep);
subset.source     = d.source(keep);
subset.settings   = d.settings;
save(file,'-struct','subset');
end