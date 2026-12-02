function result = runXiTLumpT(previousFile,outputFile)
if nargin < 1 || isempty(previousFile)
    previousFile = 'complianceHistories_four.mat';
end
if nargin < 2 || isempty(outputFile)
    outputFile = 'complianceHistories_five.mat';
end
label      = '$\rho, a, t$ (LUMP on $t$, PDE $3h$ on $a$)';
designFile = 'designXiTLumpT.mat';
tStart = tic;
tutorial = Tutorial_TopOpt2DLatticeXiTLumpTMacroNNNullSpace();
J = tutorial.getComplianceHistory();
save('complianceHistory_xiTLumpT.mat','J','label');
tutorial.saveDesign(designFile);
fprintf('%s: J(1) = %.4g, J(end) = %.4g, %d iterations, %.1f min\n',label,J(1),J(end),numel(J)-1,toc(tStart)/60);
previous = load(previousFile);
result   = [previous.result(:); struct('label',label,'compliance',J(:),'final',J(end))];
save(outputFile,'result');
plotComplianceHistories(result,'compliance_five.png',true);
plotComplianceHistories(result,'compliance_five_physical.png',false);
plotDesignFile(designFile,'xiTLumpT');
plotDesignBW(designFile,'xiTLumpT_rho_bw.png');
try
    s.designFile      = designFile;
    s.epsilon         = 0.07;
    s.elementsPerCell = 16;
    dehomogenizer = LatticeDehomogenizer(s);
    plotLatticeBW(dehomogenizer,false,'xiTLumpT_lattice_bw.png');
    fprintf('Dehomogenized volume fraction: %.4f (target %.4f)\n', ...
        dehomogenizer.computeVolumeFraction(),dehomogenizer.computeTargetVolumeFraction());
catch err
    fprintf('Dehomogenization skipped: %s\n',err.message);
end
end

function plotDesignBW(designFile,fileName)
d   = load(designFile);
rho = mean(d.rho(d.connec),2);
h   = figure('Color','w');
patch('Faces',d.connec,'Vertices',d.coord,'FaceVertexCData',rho, ...
    'FaceColor','flat','EdgeColor','none');
colormap(flipud(gray));
clim([0,1]);
axis equal off
print(h,fileName,'-dpng','-r300');
end