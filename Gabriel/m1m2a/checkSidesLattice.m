function checkSidesLattice(a,sides,settings)
if nargin < 1 || isempty(a)
    a = 0.4;
end
if nargin < 2 || isempty(sides)
    sides = [0.1 0.1; 0.6 0.6; 0.9 0.3; 0.3 0.9; 0.99 0.99];
end
if nargin < 3 || isempty(settings)
    settings = latticeSidesSettings();
end
generator = SidesLatticeDatasetGenerator(settings);
tStart    = tic;
[C,rho]   = generator.computeHomogenizationAt(a,sides);
fprintf('%d cells at a = %.3f in %.1f s\n',size(sides,1),a,toc(tStart));
names = generator.getComponentNames();
Y     = generator.tensorToVector(C);
rhoNominal = SidesLatticeDatasetGenerator.computeRho(sides(:,1),sides(:,2));
xi         = SidesLatticeDatasetGenerator.computeXi(sides(:,1),sides(:,2));
disp(table(sides(:,1),sides(:,2),rhoNominal,rho,xi,Y(:,1),Y(:,2),Y(:,3),Y(:,6), ...
    'VariableNames',{'m1','m2','rhoNominal','rhoMeasured','xi',names{1},names{2},names{3},names{6}}))
figure('Color','w')
nPlots = size(sides,1);
for k = 1:nPlots
    [X,Yc,isSolid] = generator.sampleMicrostructure(a,sides(k,1),sides(k,2),3,60);
    subplot(1,nPlots,k)
    contourf(X,Yc,double(isSolid),[0.5 0.5],'LineColor','none')
    colormap([1 1 1;0 0 0])
    axis equal off
    title(sprintf('m_1=%.2f m_2=%.2f',sides(k,1),sides(k,2)))
end
end