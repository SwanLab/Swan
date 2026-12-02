function buildRotatedSurrogate(inFile,outFile)
if nargin < 1 || isempty(inFile)
    inFile = 'latticeXiTNN_Adam_64x3_cholesky.mat';
end
if nargin < 2 || isempty(outFile)
    outFile = 'latticeRotNN_Adam_64x3_cholesky.mat';
end
v = load(inFile);
if ~isequal(v.parameterNames(:)',{'rho','a','t'})
    error('buildRotatedSurrogate:WrongParameters', ...
        'Expected parameters rho, a, t in %s and found %s.', ...
        inFile,strjoin(v.parameterNames,', '));
end
problemNN      = v.problemNN;
surrogate      = RotatedLatticeSurrogate(v.surrogate);
parameterNames = {'rho','t','alpha'};
settings       = v.settings;
report         = v.report;
save(outFile,'problemNN','surrogate','parameterNames','settings','report');
fprintf('Saved %s with parameters %s\n',outFile,strjoin(parameterNames,', '));
end