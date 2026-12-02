function result = runTurnCantilever(previousFile,outputFile)
if nargin < 1 || isempty(previousFile)
    previousFile = 'complianceHistories_six.mat';
end
if nargin < 2 || isempty(outputFile)
    outputFile = 'complianceHistories_turn.mat';
end
label      = '$\rho, a, t$ (square turn, LUMP on $t$, PDE $3h$ on $a$)';
designFile = 'designTurnT.mat';
prefix     = 'turnT';
tStart = tic;
tutorial = Tutorial_TopOpt2DLatticeTurnTMacroNNNullSpace();
J = tutorial.getComplianceHistory();
save('complianceHistory_turnT.mat','J','label');
tutorial.saveDesign(designFile);
fprintf('%s: J(1) = %.4g, J(end) = %.4g, %d iterations, %.1f min\n',label,J(1),J(end),numel(J)-1,toc(tStart)/60);
saveOpenFigures([prefix,'_monitoring']);
previous = load(previousFile);
result   = [previous.result(:); struct('label',label,'compliance',J(:),'final',J(end))];
save(outputFile,'result');
plotComplianceHistories(result,[prefix,'_compliance.png'],true);
plotComplianceHistories(result,[prefix,'_compliance_physical.png'],false);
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