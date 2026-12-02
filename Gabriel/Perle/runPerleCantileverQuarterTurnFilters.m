function result = runPerleCantileverQuarterTurnFilters(optimizerSettings)
if nargin < 1 || isempty(optimizerSettings)
    optimizerSettings = perleQuarterTurnFilterSettings();
end
o          = optimizerSettings;
label      = sprintf('$\\rho, a, t$ (quarter turn), filters $[%s]h$, $a_0 = %g$, $\\rho_0 = %g$, $\\eta^* = %g$',strjoin(compose('%g',o.filterRadius),', '),o.initialA,o.initialDensity,o.etaStar);
tag        = strrep(sprintf('filters%s_a%g_rho%g_eta%g',strjoin(compose('%g',o.filterRadius),'-'),o.initialA,o.initialDensity,o.etaStar),'.','p');
prefix     = ['perle_quarterTurn_',tag];
designFile = ['design_',prefix,'.mat'];
tStart   = tic;
tutorial = Tutorial_TopOpt2DLatticeQuarterTurnTPerleCantileverFilters(o);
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
isQuarter = contains({result.label},'quarter turn');
plotComplianceHistories(result(isQuarter),'perle_quarterTurn_compliance.png',true,0.3);
plotComplianceHistories(result(isQuarter),'perle_quarterTurn_compliance_physical.png',false,0.3);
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