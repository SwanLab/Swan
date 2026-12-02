function [report,surrogate] = runShearNN(datasetFile)
if nargin < 1 || isempty(datasetFile)
    datasetFile = fullfile('latticeShearDataset','dataset.mat');
end
s = latticeShearNNSettings();
splitXiTrainingSet(datasetFile,0.15,s.seed,'latticeShear');
makeCholeskyDataset(s.reference.trainFileName,s.data.trainFileName,s);
makeCholeskyDataset(s.reference.testFileName,s.data.testFileName,s);
[~,report,surrogate] = trainLatticeNN(s);
buildXiTSurrogate(s.outputFile,'latticeShearTNN_Adam_64x3_cholesky.mat');
v = load('latticeShearTNN_Adam_64x3_cholesky.mat','surrogate');
checkTSurrogate(v.surrogate,2);
end