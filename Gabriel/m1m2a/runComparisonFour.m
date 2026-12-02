function [result,tutorials] = runComparisonFour(overnightFile,outputFile)
if nargin < 1 || isempty(overnightFile)
    overnightFile = 'complianceHistories_overnight.mat';
end
if nargin < 2 || isempty(outputFile)
    outputFile = 'complianceHistories_four.mat';
end
overnight = load(overnightFile);
feasible  = pickCase(overnight.result,'feasible');
simpAll   = pickCase(overnight.result,'SIMP-ALL');
[rhoOnly,tutorials.rhoOnly] = runCase('$\rho$ only (square hole)', ...
    @() Tutorial_TopOpt2DDensityMacroHomogenizedNullSpace(), ...
    'complianceHistory_rhoOnly.mat','designRhoOnly.mat');
[uniform,tutorials.uniform] = runCase('$m_1, m_2, a$ (uniform start, $\rho_0 = 0.99$)', ...
    @() Tutorial_TopOpt2DLatticeSidesMacroNNNullSpace(), ...
    'complianceHistory_sidesUniform.mat','designSidesUniform.mat');
result = [rhoOnly; uniform; feasible; simpAll];
save(outputFile,'result');
plotComplianceHistories(result,'compliance_four.png',true);
plotComplianceHistories(result,'compliance_four_physical.png',false);
end

function r = pickCase(result,keyword)
labels = {result.label};
idx    = find(contains(labels,keyword),1);
if isempty(idx)
    error('runComparisonFour:CaseNotFound','No case containing "%s" in the saved results.',keyword);
end
r = result(idx);
r = struct('label',r.label,'compliance',r.compliance(:),'final',r.final);
end

function [r,t] = runCase(label,tutorial,historyFile,designFile)
fprintf('\n===== %s =====\n',label);
tStart = tic;
t = tutorial();
J = t.getComplianceHistory();
save(historyFile,'J','label');
try
    t.saveDesign(designFile);
catch err
    fprintf('saveDesign failed for %s: %s\n',label,err.message);
end
r = struct('label',label,'compliance',J(:),'final',J(end));
fprintf('%s: J(1) = %.4g, J(end) = %.4g, %d iterations, %.1f min\n',label,J(1),J(end),numel(J)-1,toc(tStart)/60);
end