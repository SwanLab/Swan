function [report,surrogate] = runQuarterTurnNN(datasetFile)
if nargin < 1 || isempty(datasetFile)
    datasetFile = fullfile('latticeQuarterTurnDataset','dataset.mat');
end
s     = latticeQuarterTurnNNSettings();
tFile = 'latticeQuarterTurnOnlyTNN_Adam_64x3_cholesky.mat';
splitXiTrainingSetInterior(datasetFile,0.15,s.seed,'latticeQuarterTurn');
makeCholeskyDataset(s.reference.trainFileName,s.data.trainFileName,s);
makeCholeskyDataset(s.reference.testFileName,s.data.testFileName,s);
[~,report,surrogate] = trainLatticeNN(s);
buildXiTSurrogate(s.outputFile,tFile);
end