function plotParallelogramTensor(file,rho,t,aValues,sMax,fileName)
if nargin < 1 || isempty(file)
    file = 'latticeParallelogramNN_Adam_64x3_cholesky.mat';
end
if nargin < 2 || isempty(rho)
    rho = 0.5;
end
if nargin < 3 || isempty(t)
    t = 0.5;
end
if nargin < 4 || isempty(aValues)
    aValues = [0,0.5,1];
end
if nargin < 5 || isempty(sMax)
    sMax = 0.8;
end
if nargin < 6
    fileName = '';
end
p  = load(file);
mU = latticeXiSettings().hole.mU;
[xiMin,xiMax] = XiLatticeDatasetGenerator.computeXiBounds(sqrt(1-rho),mU);
xi = xiMin + t*(xiMax-xiMin);
s  = linspace(-sMax,sMax,161)';
n  = numel(s);
names = {'C_{1111}','C_{2222}','C_{1122}','C_{1112}','C_{2212}','C_{1212}'};
h = figure('Color','w');
for iA = 1:numel(aValues)
    a  = aValues(iA);
    Y  = p.surrogate.computeOutputValues([rho*ones(n,1),a*ones(n,1),s,xi*ones(n,1)]);
    Y0 = p.surrogate.computeOutputValues([rho,a,0,xi]);
    for iC = 1:6
        subplot(2,3,iC)
        hold on
        line = plot(s,Y(:,iC),'-','LineWidth',1.5,'DisplayName',sprintf('a = %g',a));
        plot(0,Y0(iC),'o','Color',line.Color,'MarkerFaceColor',line.Color,'HandleVisibility','off')
        grid on
        xlabel('s')
        title(names{iC})
    end
end
subplot(2,3,1)
legend('Location','best')
sgtitle(sprintf('T(a,s) = Turn(a) Boost(s),  \\rho = %g,  \\xi = %.3f  (markers: s = 0, square turn)',rho,xi))
if ~isempty(fileName)
    print(h,fileName,'-dpng','-r300');
end
end