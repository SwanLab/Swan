function result = runOvernight(outputFile)
if nargin < 1 || isempty(outputFile)
    outputFile = 'complianceHistories_overnight.mat';
end
result = struct('label',{},'compliance',{},'final',{});
cases = {
    '$m_1, m_2, a$ (feasible start, $\rho_0 = 0.4$)', ...
    @() Tutorial_TopOpt2DLatticeSidesMacroNNNullSpace(true,'',0.4), 'designSidesFeasible.mat';
    '$\rho, a, t$ (PDE $3h$)', ...
    @() Tutorial_TopOpt2DLatticeXiTMacroNNNullSpace(), 'designXiT3h.mat';
    'SIMP-ALL', ...
    @() Tutorial05_2_TopOpt2DDensityMacroNullSpace(), '';
    };
for k = 1:size(cases,1)
    label      = cases{k,1};
    tutorial   = cases{k,2};
    designFile = cases{k,3};
    fprintf('\n===== %s =====\n',label);
    tStart = tic;
    try
        t = tutorial();
    catch err
        fprintf('%s FAILED: %s\n',label,err.message);
        continue
    end
    J = t.getComplianceHistory();
    save(sprintf('complianceHistory_case%d.mat',k),'J','label');
    if ~isempty(designFile)
        try
            t.saveDesign(designFile);
        catch err
            fprintf('saveDesign failed for %s: %s\n',label,err.message);
        end
    end
    result(end+1) = struct('label',label,'compliance',J(:),'final',J(end)); %#ok<AGROW>
    save(outputFile,'result');
    fprintf('%s: J(1) = %.4g, J(end) = %.4g, %d iterations, %.1f min\n', ...
        label,J(1),J(end),numel(J)-1,toc(tStart)/60);
    close all
end
try
    plotComplianceHistories(result,'compliance_overnight.png',true);
    plotComplianceHistories(result,'compliance_overnight_physical.png',false);
catch err
    fprintf('Plot failed: %s (histories are saved in %s)\n',err.message,outputFile);
end
end