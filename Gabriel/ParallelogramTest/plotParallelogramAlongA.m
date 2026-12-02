function plotParallelogramAlongA(file,rho,s,t,aMax,fileName)
if nargin < 1 || isempty(file)
    file = 'latticeParallelogramTNN_Adam_64x3_cholesky.mat';
end
if nargin < 2 || isempty(rho)
    rho = 0.5;
end
if nargin < 3 || isempty(s)
    s = 0;
end
if nargin < 4 || isempty(t)
    t = [0.5,0.8];
end
if nargin < 5 || isempty(aMax)
    aMax = 3;
end
if nargin < 6
    fileName = '';
end
p = load(file);
a = linspace(-aMax,aMax,601)';
n = numel(a);
names = {'C_{1111}','C_{2222}','C_{1122}','C_{1112}','C_{2212}','C_{1212}'};
hValue = figure('Color','w');
hSlope = figure('Color','w');
for iT = 1:numel(t)
    X = [rho*ones(n,1),a,s*ones(n,1),t(iT)*ones(n,1)];
    [Y,dY] = p.surrogate.computeOutputValuesAndGradient(X);
    dYda   = reshape(dY(2,:,:),6,n)';
    label  = sprintf('t = %g',t(iT));
    for iC = 1:6
        figure(hValue)
        subplot(2,3,iC)
        hold on
        plot(a,Y(:,iC),'-','LineWidth',1.5,'DisplayName',label)
        grid on
        xlabel('a')
        title(names{iC})
        figure(hSlope)
        subplot(2,3,iC)
        hold on
        plot(a,dYda(:,iC),'-','LineWidth',1.5,'DisplayName',label)
        grid on
        xlabel('a')
        title(['\partial ',names{iC},' / \partial a'])
    end
end
figure(hValue)
subplot(2,3,1)
legend('Location','best')
sgtitle(sprintf('Tensor along a,  \\rho = %g,  s = %g',rho,s))
figure(hSlope)
subplot(2,3,1)
legend('Location','best')
sgtitle(sprintf('Derivative in a,  \\rho = %g,  s = %g',rho,s))
if ~isempty(fileName)
    print(hValue,[fileName,'_value.png'],'-dpng','-r300');
    print(hSlope,[fileName,'_derivative.png'],'-dpng','-r300');
end
end