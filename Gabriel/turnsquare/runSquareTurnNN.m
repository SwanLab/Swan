function [report,surrogate] = runSquareTurnNN(datasetFile)
if nargin < 1 || isempty(datasetFile)
    datasetFile = fullfile('latticeSquareTurnDataset','dataset.mat');
end
s     = latticeSquareTurnNNSettings();
tFile = 'latticeSquareTurnTNN_Adam_64x3_cholesky.mat';
splitXiTrainingSet(datasetFile,0.15,s.seed,'latticeSquareTurn');
makeCholeskyDataset(s.reference.trainFileName,s.data.trainFileName,s);
makeCholeskyDataset(s.reference.testFileName,s.data.testFileName,s);
[~,report,surrogate] = trainLatticeNN(s);
buildXiTSurrogate(s.outputFile,tFile);
v = load(tFile,'surrogate');
checkTSurrogate(v.surrogate,1);
end