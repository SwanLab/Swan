function result = compareComplianceHistories(tutorials,labels,fileName)
if nargin < 1 || isempty(tutorials)
    tutorials = {@Tutorial_TopOpt2DDensityMacroHomogenizedNullSpace, ...
        @Tutorial_TopOpt2DLatticeXiTMacroNNNullSpace};
end
if nargin < 2 || isempty(labels)
    labels = {'$\rho$ only (square hole)','$\rho, a, t$ (lattice)'};
end
if nargin < 3
    fileName = '';
end
nCases = numel(tutorials);
result = struct('label',labels,'compliance',cell(1,nCases),'final',cell(1,nCases));
for k = 1:nCases
    t = tutorials{k}();
    result(k).compliance = t.getComplianceHistory();
    result(k).final      = result(k).compliance(end);
end
figure('Color','w');
hold on
for k = 1:nCases
    J = result(k).compliance;
    plot(0:numel(J)-1,J,'LineWidth',1.6, ...
        'DisplayName',sprintf('%s  (final %.4g, %d iterations)', ...
        result(k).label,result(k).final,numel(J)-1));
end
set(gca,'YScale','log');
grid on
xlabel('Iteration','Interpreter','latex');
ylabel('Compliance $\frac{1}{2}\int_\Omega \varepsilon : C : \varepsilon \, d\Omega$','Interpreter','latex');
legend('Location','northeast','Interpreter','latex');
title('Volume fraction 0.40','Interpreter','latex');
if ~isempty(fileName)
    print(gcf,fileName,'-dpng','-r300');
end
end