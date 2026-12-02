function checkXiLattice(rho,a)
if nargin < 1
    rho = 0.8;
end
if nargin < 2
    a = 0;
end
generator = XiLatticeDatasetGenerator(latticeXiSettings());
scale     = generator.computeScales(rho);
tValues   = [0,0.5,1];
fprintf('%6s %6s %8s %8s %8s %8s %8s\n','t','xi','rho','C1111','C2222','C1122','C1212');
figure
for i = 1:numel(tValues)
    [C,rhoReal,xi] = generator.computeHomogenizationAt(rho,a,tValues(i));
    fprintf('%6.2f %6.3f %8.4f %8.4f %8.4f %8.4f %8.4f\n',tValues(i),xi,rhoReal, ...
        C(1,1,1,1),C(2,2,2,2),C(1,1,2,2),C(1,2,1,2));
    [X,Y,isSolid] = generator.sampleMicrostructure(scale,[a,tValues(i)],3,100);
    subplot(1,numel(tValues),i)
    contourf(X,Y,double(isSolid),[0.5 0.5])
    colormap([1 1 1;0.3 0.3 0.3])
    axis equal tight
    title(sprintf('\\rho = %g, a = %g, t = %g, \\xi = %.3f',rho,a,tValues(i),xi))
end
end