function C = checkCellConvergence(a,t,rho,divUnits,settings)
if nargin < 1 || isempty(a)
    a = 0.95;
end
if nargin < 2 || isempty(t)
    t = 0.5;
end
if nargin < 3 || isempty(rho)
    rho = 0.5;
end
if nargin < 4 || isempty(divUnits)
    divUnits = [80, 160, 320];
end
if nargin < 5 || isempty(settings)
    settings = latticeXiSettings();
end
n = numel(divUnits);
C = zeros(n,6);
for k = 1:n
    s = settings;
    s.mesh.divUnit = divUnits(k);
    generator = XiLatticeDatasetGenerator(s);
    tStart = tic;
    [Ck,rhoK,xiK] = generator.computeHomogenizationAt(rho,a,t);
    C(k,:) = generator.tensorToVector(Ck);
    fprintf('divUnit %4d | rho %.4f | xi %.4f | %6.1f s | %s\n', ...
        divUnits(k),rhoK,xiK,toc(tStart),mat2str(C(k,:),5));
end
names = generator.getComponentNames();
rel   = abs(C(1:end-1,:) - C(end,:))./max(abs(C(end,:)),eps);
disp(array2table(rel,'VariableNames',cellstr(names), ...
    'RowNames',arrayfun(@(d) sprintf('divUnit %d vs %d',d,divUnits(end)),divUnits(1:end-1),'UniformOutput',false)))
end