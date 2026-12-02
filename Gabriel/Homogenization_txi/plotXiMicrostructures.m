function plotXiMicrostructures(geometry,rhoValues,nCells,resolution,settings)
if nargin < 1 || isempty(geometry)
    geometry = [0 0; 0 0.25; 0 0.5; 0 0.75; 0 1; 0.5 0.25; 0.5 0.75; -0.5 0.75; 0.8 0.5];
end
if nargin < 2 || isempty(rhoValues)
    rhoValues = [0.5 0.8];
end
if nargin < 3 || isempty(nCells)
    nCells = 3;
end
if nargin < 4 || isempty(resolution)
    resolution = 120;
end
if nargin < 5 || isempty(settings)
    settings = latticeXiSettings();
end
generator = XiLatticeDatasetGenerator(settings);
scales    = generator.computeScales(rhoValues);
nRho      = numel(rhoValues);
nGeom     = size(geometry,1);
figure('Color','w')
tiledlayout(nRho,nGeom,'TileSpacing','compact','Padding','compact')
for i = 1:nRho
    for j = 1:nGeom
        nexttile
        [X,Y,isSolid,T] = generator.sampleMicrostructure(scales(i),geometry(j,:),nCells,resolution);
        xi = generator.computeXi(scales(i),geometry(j,2));
        pcolor(X,Y,double(isSolid))
        shading flat
        colormap(gca,[1 1 1; 0.15 0.15 0.15])
        caxis([0 1])
        hold on
        corners = T*([0 1 1 0 0; 0 0 1 1 0] + floor(nCells/2));
        plot(corners(1,:),corners(2,:),'r-','LineWidth',1.2)
        axis equal off
        title(sprintf('a = %.2f, \\xi = %.2f, \\rho = %.2f',geometry(j,1),xi,rhoValues(i)),'FontWeight','normal')
    end
end
end