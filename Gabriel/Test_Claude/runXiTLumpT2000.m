function result = runXiTLumpT2000(previousFile,outputFile)
if nargin < 1 || isempty(previousFile)
    previousFile = 'complianceHistories_four.mat';
end
if nargin < 2 || isempty(outputFile)
    outputFile = 'complianceHistories_five_2000.mat';
end
label      = '$\rho, a, t$ (LUMP on $t$, PDE $3h$ on $a$, 2000 it.)';
designFile = 'designXiTLumpT2000.mat';
prefix     = 'xiTLumpT2000';
tStart = tic;
tutorial = Tutorial_TopOpt2DLatticeXiTLumpTMacroNNNullSpace();
J = tutorial.getComplianceHistory();
save('complianceHistory_xiTLumpT2000.mat','J','label');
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
try
    s.designFile      = designFile;
    s.epsilon         = 0.07;
    s.elementsPerCell = 16;
    dehomogenizer = LatticeDehomogenizer(s);
    plotLatticeBW(dehomogenizer,false,[prefix,'_lattice_bw.png']);
    fprintf('Dehomogenized volume fraction: %.4f (target %.4f)\n', ...
        dehomogenizer.computeVolumeFraction(),dehomogenizer.computeTargetVolumeFraction());
catch err
    fprintf('Dehomogenization skipped: %s\n',err.message);
end
end

function saveOpenFigures(prefix)
figs = findall(0,'Type','figure');
for k = 1:numel(figs)
    print(figs(k),sprintf('%s_fig%d.png',prefix,figs(k).Number),'-dpng','-r200');
    savefig(figs(k),sprintf('%s_fig%d.fig',prefix,figs(k).Number));
end
end