function summary = analyzeConvergenceStudy(inputFile)
    if nargin < 1
        inputFile = 'convergenceStudy_rho.mat';
    end
    data     = load(inputFile);
    results  = addMissingStrategy(data.results);
    study    = data.study;
    settings = latticeSettings();
    E        = settings.material.E;
    baseVoid = settings.material.voidRatio;
    if isfield(study,'baseVoid')
        baseVoid = study.baseVoid;
    end
    meshRows = results(results.voidRatio == baseVoid,:);
    cases    = unique(meshRows(:,{'strategy','a','b','rho'}));
    summary.mesh       = analyzeMesh(meshRows,cases,study.divUnit);
    summary.strategies = compareStrategies(meshRows,max(study.divUnit));
    format shortG
    disp('Relative error of the smallest eigenvalue vs finest mesh of the same strategy (%)')
    disp(summary.mesh.smallest)
    disp('Relative error of the largest eigenvalue vs finest mesh of the same strategy (%)')
    disp(summary.mesh.largest)
    disp('Eigenvalues at the finest mesh for each strategy')
    disp(summary.strategies)
    if ~isempty(study.voidRatio)
        summary.void = analyzeVoid(results,cases,study,baseVoid,E);
        disp('Effect of the void stiffness on the smallest eigenvalue (%)')
        disp(summary.void)
    end
    if numel(study.divUnit) > 1
        plotMeshConvergence(summary.mesh.errorSmallest,cases,study.divUnit);
    end
end

function results = addMissingStrategy(results)
    if ~ismember('strategy',results.Properties.VariableNames)
        results.strategy = categorical(repmat("Mapped",height(results),1));
    end
end

function out = analyzeMesh(rows,cases,divUnit)
    nCases = height(cases);
    nDiv   = numel(divUnit);
    finest = max(divUnit);
    errMin = zeros(nCases,nDiv);
    errMax = zeros(nCases,nDiv);
    for i = 1:nCases
        sel = rows(isCase(rows,cases(i,:)),:);
        ref = sel.eigenvalues(sel.divUnit == finest,:);
        for j = 1:nDiv
            lambda      = sel.eigenvalues(sel.divUnit == divUnit(j),:);
            err         = abs(lambda-ref)./abs(ref);
            errMin(i,j) = err(1);
            errMax(i,j) = err(end);
        end
    end
    names             = matlab.lang.makeValidName(compose('div%d',divUnit));
    out.smallest      = [cases,array2table(100*errMin,'VariableNames',names)];
    out.largest       = [cases,array2table(100*errMax,'VariableNames',names)];
    out.errorSmallest = errMin;
end

function out = compareStrategies(rows,finest)
    rows       = rows(rows.divUnit == finest,:);
    strategies = unique(rows.strategy);
    geometries = unique(rows(:,{'a','b','rho'}));
    nGeom      = height(geometries);
    nStrategy  = numel(strategies);
    lambdaMin  = zeros(nGeom,nStrategy);
    lambdaMax  = zeros(nGeom,nStrategy);
    for i = 1:nGeom
        g = geometries(i,:);
        for k = 1:nStrategy
            sel = rows(rows.strategy == strategies(k) & rows.a == g.a & rows.b == g.b & rows.rho == g.rho,:);
            lambdaMin(i,k) = sel.eigenvalues(1,1);
            lambdaMax(i,k) = sel.eigenvalues(1,end);
        end
    end
    names  = string(strategies(:))';
    spread = 100*(max(lambdaMin,[],2)-min(lambdaMin,[],2))./min(lambdaMin,[],2);
    out    = [geometries, ...
              array2table(lambdaMin,'VariableNames',cellstr("lambdaMin_"+names)), ...
              array2table(lambdaMax,'VariableNames',cellstr("lambdaMax_"+names)), ...
              table(spread,'VariableNames',{'lambdaMinSpreadPercent'})];
end

function out = analyzeVoid(results,cases,study,baseVoid,E)
    nCases    = height(cases);
    nVoid     = numel(study.voidRatio);
    atDiv     = results(results.divUnit == study.voidDivUnit,:);
    lambdaMin = zeros(nCases,1);
    relDiff   = zeros(nCases,nVoid);
    for i = 1:nCases
        sel          = atDiv(isCase(atDiv,cases(i,:)),:);
        ref          = sel.eigenvalues(sel.voidRatio == baseVoid,1);
        lambdaMin(i) = ref;
        for k = 1:nVoid
            lambda       = sel.eigenvalues(sel.voidRatio == study.voidRatio(k),1);
            relDiff(i,k) = 100*abs(lambda-ref)/abs(ref);
        end
    end
    ratio = lambdaMin/(baseVoid*E);
    names = matlab.lang.makeValidName(compose('void%.0e',study.voidRatio));
    out   = [cases,table(lambdaMin,ratio,'VariableNames',{'lambdaMin','lambdaMinOverVoid'}), ...
             array2table(relDiff,'VariableNames',names)];
end

function is = isCase(rows,c)
    is = rows.strategy == c.strategy & rows.a == c.a & rows.b == c.b & rows.rho == c.rho;
end

function plotMeshConvergence(errMin,cases,divUnit)
    strategies = unique(cases.strategy);
    nStrategy  = numel(strategies);
    coarse     = divUnit < max(divUnit);
    figure
    for k = 1:nStrategy
        subplot(1,nStrategy,k)
        sel = cases.strategy == strategies(k);
        loglog(divUnit(coarse),100*errMin(sel,coarse)','-o')
        grid on
        xlabel('divUnit')
        ylabel('Smallest eigenvalue error (%)')
        title(char(strategies(k)))
        labels = compose('a=%.2f b=%.2g \\rho=%.2g',cases.a(sel),cases.b(sel),cases.rho(sel));
        legend(labels,'Location','southwest','FontSize',7)
    end
end