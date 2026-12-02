function err = compareSquareDensityVsSurrogate(vademecumFile,surrogateFile)
if nargin < 1 || isempty(vademecumFile)
    vademecumFile = 'SquareDensity.mat';
end
if nargin < 2 || isempty(surrogateFile)
    surrogateFile = 'latticeXiNN_Adam_64x3_cholesky.mat';
end
v   = load(vademecumFile);
s   = load(surrogateFile);
rho = v.rho(:);
X   = [rho,zeros(size(rho)),pi/4*ones(size(rho))];
Y   = s.surrogate.computeOutputValues(X);
components = {[1 1 1 1],[2 2 2 2],[1 1 2 2],[1 2 1 2]};
names      = {'C1111','C2222','C1122','C1212'};
columns    = [1 2 3 6];
err = zeros(numel(components),1);
figure('Color','w');
for k = 1:numel(components)
    c  = components{k};
    Cv = squeeze(v.mat(c(1),c(2),c(3),c(4),:));
    Cs = Y(:,columns(k));
    err(k) = norm(Cv-Cs)/max(norm(Cv),eps);
    subplot(2,2,k)
    plot(rho,Cv,'k-',rho,Cs,'r--','LineWidth',1.4)
    xlabel('\rho'); ylabel(names{k}); grid on
    legend('SquareDensity','surrogate (a=0, \xi=\pi/4)','Location','northwest')
end
disp(table(err,'RowNames',names,'VariableNames',{'relativeDifference'}))
end