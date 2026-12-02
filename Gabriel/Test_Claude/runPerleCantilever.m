function result = runPerleCantilever(caseName)
if nargin < 1 || isempty(caseName)
    caseName = 'turn';
end
switch caseName
    case 'turn'
        create = @() Tutorial_TopOpt2DLatticeTurnTPerleCantilever();
        label  = '$\rho, a, t$ (square turn)';
    case 'parallelogram'
        create = @() Tutorial_TopOpt2DLatticeParallelogramTPerleCantilever();
        label  = '$\rho, a, s, t$ (parallelogram)';
    case 'parallelogramPDE'
        create = @() Tutorial_TopOpt2DLatticeParallelogramTPerleCantileverPDE();
        label  = '$\rho, a, s, t$ (parallelogram, PDE $2h$ on all, $|a| \le 3$)';
    case 'turnFeasible'
        create = @() Tutorial_TopOpt2DLatticeTurnTPerleCantileverFeasibleStart();
        label  = '$\rho, a, t$ (square turn, start $\rho_0 = 0.3$)';
    case 'parallelogramFeasible'
        create = @() Tutorial_TopOpt2DLatticeParallelogramTPerleCantileverFeasibleStart();
        label  = '$\rho, a, s, t$ (parallelogram, start $\rho_0 = 0.3$)';
    otherwise
        error('runPerleCantilever:UnknownCase','Unknown case: %s',caseName);
end
prefix     = ['perle_',caseName];
designFile = ['design_',prefix,'.mat'];
tStart   = tic;
tutorial = create();
J = tutorial.getComplianceHistory();
save(['complianceHistory_',prefix,'.mat'],'J','label');
tutorial.saveDesign(designFile);
fprintf('%s: J(1) = %.4g, J(end) = %.4g, %d iterations, %.1f min\n',label,J(1),J(end),numel(J)-1,toc(tStart)/60);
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