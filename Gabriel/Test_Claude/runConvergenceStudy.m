function results = runConvergenceStudy(study,outputFile)
if nargin < 1
    study = convergenceStudySettings();
end
if nargin < 2
    outputFile = sprintf('convergenceStudy_%s.mat',study.fixed);
end
base           = latticeSettings();
study.baseVoid = base.material.voidRatio;
if ~isfield(study,'strategies')
    study.strategies = {base.mesh.strategy};
end
levels = {};
for iStrategy = 1:numel(study.strategies)
    strategy    = study.strategies{iStrategy};
    fixedScales = computeFixedScales(base,study,strategy);
    for divUnit = study.divUnit
        levels{end+1} = runLevel(base,strategy,divUnit,study.baseVoid,study,fixedScales);
        results = vertcat(levels{:});
        save(outputFile,'results','study');
    end
    for voidRatio = study.voidRatio
        levels{end+1} = runLevel(base,strategy,study.voidDivUnit,voidRatio,study,fixedScales);
        results = vertcat(levels{:});
        save(outputFile,'results','study');
    end
end
end

function scales = computeFixedScales(base,study,strategy)
switch study.fixed
    case 'geometry'
        finest = createGenerator(base,strategy,max(study.divUnit),study.baseVoid);
        scales = finest.computeScales(study.rho);
    case 'rho'
        scales = [];
    otherwise
        error('runConvergenceStudy:UnknownFixedQuantity','Use ''rho'' or ''geometry''.');
end
end

function g = createGenerator(base,strategy,divUnit,voidRatio)
s = base;
s.mesh.strategy      = strategy;
s.mesh.divUnit       = divUnit;
s.material.voidRatio = voidRatio;
g = LatticeDatasetGenerator(s);
end

function rows = runLevel(base,strategy,divUnit,voidRatio,study,fixedScales)
g = createGenerator(base,strategy,divUnit,voidRatio);
if isempty(fixedScales)
    scales = g.computeScales(study.rho);
else
    scales = fixedScales;
end
nGeom = size(study.geometry,1);
nRho  = numel(study.rho);
rows  = cell(nGeom*nRho,1);
k     = 0;
for iGeom = 1:nGeom
    params = study.geometry(iGeom,:);
    for iRho = 1:nRho
        tStart  = tic;
        [C,measuredRho] = g.computeHomogenizationAtScale(scales(iRho),params);
        k       = k + 1;
        rows{k} = createRow(strategy,divUnit,voidRatio,params,study.rho(iRho),measuredRho,scales(iRho),C,toc(tStart));
        fprintf('%-8s | divUnit %4d | void %.0e | a %.2f | b %.2f | rho %.2f (%.4f) | %6.1f s\n', ...
            strategy,divUnit,voidRatio,params(1),params(2),study.rho(iRho),measuredRho,rows{k}.time);
    end
end
rows = vertcat(rows{:});
end

function row = createRow(strategy,divUnit,voidRatio,params,rho,measuredRho,scale,C,time)
M   = toMandel(C);
row = table(categorical(string(strategy)),divUnit,voidRatio,params(1),params(2),rho,measuredRho,scale,{M},sort(eig(M))',time, ...
    'VariableNames',{'strategy','divUnit','voidRatio','a','b','rho','measuredRho','scale','mandel','eigenvalues','time'});
end