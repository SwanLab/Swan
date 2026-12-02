function result = runPerleCantileverOptimizer(geometry,optimizerSettings)
if nargin < 1 || isempty(geometry)
    geometry = 'parallelogram';
end
if nargin < 2 || isempty(optimizerSettings)
    optimizerSettings = perleOptimizerSettings();
end
switch geometry
    case 'turn'
        create    = @(s) Tutorial_TopOpt2DLatticeTurnTPerleCantileverOptimizer(s);
        variables = '$\rho, a, t$';
    case 'parallelogram'
        create    = @(s) Tutorial_TopOpt2DLatticeParallelogramTPerleCantileverOptimizer(s);
        variables = '$\rho, a, s, t$';
    otherwise
        error('runPerleCantileverOptimizer:UnknownGeometry','Unknown geometry: %s',geometry);
end
o          = optimizerSettings;
label      = sprintf('%s, $\\eta^* = %g$, $\\delta = %g$, $\\tau_{max} = %g$',variables,o.etaStar,o.delta,o.tauMax);
tag        = strrep(sprintf('eta%g_delta%g_tau%g',o.etaStar,o.delta,o.tauMax),'.','p');
prefix     = ['perle_',geometry,'_',tag];
designFile = ['design_',prefix,'.mat'];
tStart   = tic;
tutorial = create(o);
J = tutorial.getComplianceHistory();
save(['complianceHistory_',prefix,'.mat'],'J','label','optimizerSettings');
tutorial.saveDesign(designFile);
fprintf('%s: J(1) = %.4g, max J = %.4g, J(end) = %.4g, %d iterations, %.1f min\n',label,J(1),max(J),J(end),numel(J)-1,toc(tStart)/60);
fprintf('Compliance as in the thesis (load times displacement) = %.4f, reference 2.729\n',2*J(end));
saveOpenFigures([prefix,'_monitoring']);
result = struct('label',label,'compliance',J(:),'final',J(end));
resultsFile = 'complianceHistories_perle.mat';
if isfile(resultsFile)
    previous = load(resultsFile);
    keep     = ~strcmp({previous.result.label},label);
    result   = [previous.result(keep); result];
end
save(resultsFile,'result');
plotComplianceHistories(result,'perle_compliance.png',true);
plotComplianceHistories(result,'perle_compliance_physical.png',false);
plotDesignFile(designFile,prefix);
plotDesignRhoBW(designFile,[prefix,'_rho_bw.png']);
end

function saveOpenFigures(prefix)
figs = findall(0,'Type','figure');
for k = 1:numel(figs)
    print(figs(k),sprintf('%s_fig%d.png',prefix,figs(k).Number),'-dpng','-r200');
    savefig(figs(k),sprintf('%s_fig%d.fig',prefix,figs(k).Number));
end
end