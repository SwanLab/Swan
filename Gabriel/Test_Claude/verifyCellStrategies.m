function report = verifyCellStrategies(settings,rho,geometry,strategies)
if nargin < 1 || isempty(settings)
    settings = latticeSettings();
end
if nargin < 2 || isempty(rho)
    rho = 0.5;
end
if nargin < 3 || isempty(geometry)
    geometry = [0 1; 0.35 1.4];
end
if nargin < 4 || isempty(strategies)
    strategies = {'Mapped','Adapted','Reduced'};
end
rows = {};
for iGeom = 1:size(geometry,1)
    params    = geometry(iGeom,:);
    reference = [];
    for k = 1:numel(strategies)
        s = settings;
        s.mesh.strategy = strategies{k};
        g = LatticeDatasetGenerator(s);
        tStart  = tic;
        [C,rhoMeasured] = g.computeHomogenizationAtScale(g.computeScales(rho),params);
        time = toc(tStart);
        M = toMandel(C);
        if isempty(reference)
            reference = M;
        end
        rows{end+1} = table(string(strategies{k}),params(1),params(2),rhoMeasured, ...
            string(mat2str(g.computeDivisions(params))),norm(M-reference,'fro')/norm(reference,'fro'), ...
            min(eig(M)),max(eig(M)),time, ...
            'VariableNames',{'strategy','a','b','rho','divisions','relDiffToFirst','minEigenvalue','maxEigenvalue','time'});
    end
end
report = vertcat(rows{:});
disp(report)
end