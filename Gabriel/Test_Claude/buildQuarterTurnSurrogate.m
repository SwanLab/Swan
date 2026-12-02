function buildQuarterTurnSurrogate(inFile,outFile)
if nargin < 1 || isempty(inFile)
    inFile = 'latticeXiTNN_Adam_64x3_cholesky.mat';
end
if nargin < 2 || isempty(outFile)
    outFile = 'latticeQuarterTurnTNN_Adam_64x3_cholesky.mat';
end
v = load(inFile);
names = v.parameterNames(:)';
if numel(names) ~= 3 || ~isequal(names(1:2),{'rho','a'})
    error('buildQuarterTurnSurrogate:WrongParameters', ...
        'Expected parameters rho, a and a hole shape parameter in %s and found %s.', ...
        inFile,strjoin(names,', '));
end
problemNN      = v.problemNN;
surrogate      = QuarterTurnParallelogramSurrogate(v.surrogate);
parameterNames = {'rho','a','s',names{3}};
settings       = v.settings;
report         = v.report;
save(outFile,'problemNN','surrogate','parameterNames','settings','report');
fprintf('Saved %s with parameters %s\n',outFile,strjoin(parameterNames,', '));
end