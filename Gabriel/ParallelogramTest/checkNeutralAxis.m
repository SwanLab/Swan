function report = checkNeutralAxis(designFile,surrogateFile,rhoValues,fileName)
if nargin < 1 || isempty(designFile)
    designFile = 'design_perle_parallelogram_pde3h_rho0p99_eta0p6.mat';
end
if nargin < 2 || isempty(surrogateFile)
    surrogateFile = 'latticeParallelogramTNN_Adam_64x3_cholesky.mat';
end
if nargin < 3 || isempty(rhoValues)
    rhoValues = [0.3 0.5 0.7 0.9 0.99];
end
if nargin < 4
    fileName = '';
end
d = load(designFile);
p = load(surrogateFile);
x = d.coord(:,1);
y = d.coord(:,2);
xMid = nearestValue(x,(min(x)+max(x))/2);
yMid = nearestValue(y,(min(y)+max(y))/2);
onAxis = find(abs(y-yMid) < 1e-9);
onCut  = find(abs(x-xMid) < 1e-9);
[~,iA] = sort(x(onAxis));
[~,iC] = sort(y(onCut));
onAxis = onAxis(iA);
onCut  = onCut(iC);
fields = {d.rho(:),d.a(:),d.s(:),d.t(:)};
names  = {'\rho','a','s','t'};
hAxis = plotCut(x(onAxis),fields,names,onAxis,'x',sprintf('Along the neutral axis, y = %g',yMid));
hCut  = plotCut(y(onCut),fields,names,onCut,'y',sprintf('Vertical cut, x = %g',xMid));
fprintf('\nOn the neutral axis (y = %g), %d nodes:\n',yMid,numel(onAxis));
fprintf('  max |a| = %.4f,  max |s| = %.4f\n',max(abs(d.a(onAxis))),max(abs(d.s(onAxis))));
fprintf('  rho: min %.3f, mean %.3f, max %.3f\n',min(d.rho(onAxis)),mean(d.rho(onAxis)),max(d.rho(onAxis)));
fprintf('Whole domain: max |a| = %.4f, max |s| = %.4f, mean rho = %.3f\n',max(abs(d.a)),max(abs(d.s)),mean(d.rho));
aValues = [0 0.5 1];
nRho    = numel(rhoValues);
nA      = numel(aValues);
[R,A]   = ndgrid(rhoValues,aValues);
nGrid   = numel(R);
shear   = reshape(computeShearCompliance(p.surrogate,[R(:),A(:),zeros(nGrid,1),0.5*ones(nGrid,1)]),nRho,nA);
fprintf('\nEnergy under unit shear stress (s = 0, t = 0.5), lower is stiffer:\n');
fprintf('   rho      a = 0     a = 0.5     a = 1    ratio a=0 / a=1\n');
for i = 1:nRho
    fprintf('  %5.2f  %9.4g  %9.4g  %9.4g  %9.2f\n',rhoValues(i),shear(i,1),shear(i,2),shear(i,3),shear(i,1)/shear(i,3));
end
nAxis  = numel(onAxis);
rhoA   = d.rho(onAxis);
actual = computeShearCompliance(p.surrogate,[rhoA(:),reshape(d.a(onAxis),[],1),reshape(d.s(onAxis),[],1),reshape(d.t(onAxis),[],1)]);
turned = computeShearCompliance(p.surrogate,[rhoA(:),ones(nAxis,1),zeros(nAxis,1),0.5*ones(nAxis,1)]);
hShear = figure('Color','w');
semilogy(x(onAxis),actual,'-','LineWidth',1.5,'DisplayName','cell of the design')
hold on
semilogy(x(onAxis),turned,'--','LineWidth',1.5,'DisplayName','same \rho, a = 1, s = 0, t = 0.5')
grid on
xlabel('x')
ylabel('energy under unit shear stress')
title('Shear compliance along the neutral axis')
legend('Location','best')
if ~isempty(fileName)
    print(hAxis,[fileName,'_axis.png'],'-dpng','-r300');
    print(hCut,[fileName,'_cut.png'],'-dpng','-r300');
    print(hShear,[fileName,'_shear.png'],'-dpng','-r300');
end
report.rhoValues = rhoValues;
report.aValues   = aValues;
report.shear     = shear;
report.xAxis     = x(onAxis);
report.actual    = actual;
report.turned    = turned;
end

function v = nearestValue(values,target)
[~,i] = min(abs(values-target));
v     = values(i);
end

function h = plotCut(position,fields,names,nodes,axisName,figureTitle)
h = figure('Color','w');
n = numel(fields);
for k = 1:n
    subplot(n,1,k)
    plot(position,fields{k}(nodes),'-','LineWidth',1.5)
    grid on
    ylabel(names{k})
end
xlabel(axisName)
sgtitle(figureTitle)
end

function w = computeShearCompliance(surrogate,X)
Y = surrogate.computeOutputValuesAndGradient(X);
n = size(X,1);
w = zeros(n,1);
for k = 1:n
    C    = [Y(k,1) Y(k,3) Y(k,4); Y(k,3) Y(k,2) Y(k,5); Y(k,4) Y(k,5) Y(k,6)];
    S    = inv(C);
    w(k) = 0.5*S(3,3);
end
end