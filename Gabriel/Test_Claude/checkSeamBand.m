function report = checkSeamBand(designFile,xCut,stressAngle,surrogateFile,rhoValues,fileName)
if nargin < 2 || isempty(xCut)
    xCut = 4;
end
if nargin < 3 || isempty(stressAngle)
    stressAngle = 0;
end
if nargin < 4 || isempty(surrogateFile)
    surrogateFile = 'latticeQuarterTurnOnlyTNN_Adam_64x3_cholesky.mat';
end
if nargin < 5 || isempty(rhoValues)
    rhoValues = [0.3 0.5 0.7 0.9 0.99];
end
if nargin < 6
    fileName = '';
end
d = load(designFile);
p = load(surrogateFile);
x = d.coord(:,1);
y = d.coord(:,2);
[~,iNear] = min(abs(x-xCut));
onCut  = find(abs(x-x(iNear)) < 1e-9);
[~,order] = sort(y(onCut));
onCut  = onCut(order);
yCut   = y(onCut);
rho    = reshape(d.rho(onCut),[],1);
a      = reshape(d.a(onCut),[],1);
t      = reshape(d.t(onCut),[],1);
n      = numel(onCut);
actual  = computeUniaxialEnergy(p.surrogate,[rho,a,t],stressAngle);
aligned = min(computeUniaxialEnergy(p.surrogate,[rho,zeros(n,1),ones(n,1)],stressAngle), ...
    computeUniaxialEnergy(p.surrogate,[rho,zeros(n,1),zeros(n,1)],stressAngle));
h = figure('Color','w');
values = {rho,a,t};
names  = {'\rho','a','t'};
for k = 1:3
    subplot(4,1,k)
    plot(yCut,values{k},'-','LineWidth',1.5)
    grid on
    ylabel(names{k})
end
subplot(4,1,2)
yline(0.5,'k:');
subplot(4,1,3)
yline(0.5,'k:');
subplot(4,1,4)
semilogy(yCut,actual,'-','LineWidth',1.5,'DisplayName','cell of the design')
hold on
semilogy(yCut,aligned,'--','LineWidth',1.5,'DisplayName','same \rho, walls along x and y, best t')
grid on
ylabel('energy')
xlabel('y')
legend('Location','best')
sgtitle(sprintf('Vertical cut, x = %g, unit stress at %g degrees',x(iNear),stressAngle))
cases = [0 1; 1 0; 0.5 0.5; 0.25 0.75; 0.75 0.25];
nRho  = numel(rhoValues);
table = zeros(nRho,size(cases,1));
for j = 1:size(cases,1)
    X = [rhoValues(:),cases(j,1)*ones(nRho,1),cases(j,2)*ones(nRho,1)];
    table(:,j) = computeUniaxialEnergy(p.surrogate,X,stressAngle);
end
fprintf('\nEnergy under unit stress at %g degrees, lower is stiffer:\n',stressAngle);
fprintf('   rho ');
for j = 1:size(cases,1)
    fprintf('  a=%.2f,t=%.2f',cases(j,1),cases(j,2));
end
fprintf('\n');
for i = 1:nRho
    fprintf('  %5.2f',rhoValues(i));
    fprintf('  %13.4g',table(i,:));
    fprintf('\n');
end
inBand = abs(a-0.5) < 0.15 & abs(t-0.5) < 0.25;
fprintf('\nOn the cut x = %g: rho mean %.3f, rho where a and t are both near 0.5: %.3f (%d nodes)\n', ...
    x(iNear),mean(rho),mean(rho(inBand)),nnz(inBand));
if ~isempty(fileName)
    print(h,[fileName,'.png'],'-dpng','-r300');
end
report.y       = yCut;
report.rho     = rho;
report.a       = a;
report.t       = t;
report.actual  = actual;
report.aligned = aligned;
report.cases   = cases;
report.table   = table;
end

function w = computeUniaxialEnergy(surrogate,X,angle)
Y     = surrogate.computeOutputValues(X);
c     = cosd(angle);
s     = sind(angle);
sigma = [c^2; s^2; c*s];
n     = size(X,1);
w     = zeros(n,1);
for k = 1:n
    C    = [Y(k,1) Y(k,3) Y(k,4); Y(k,3) Y(k,2) Y(k,5); Y(k,4) Y(k,5) Y(k,6)];
    w(k) = 0.5*sigma'*(C\sigma);
end
end