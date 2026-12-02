function plotXiMicrostructuresAngles(geometry,rhoValues,nCells,resolution,settings)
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
        xi     = generator.computeXi(scales(i),geometry(j,2));
        theta  = atan2d(T(2,:),T(1,:));
        pcolor(X,Y,double(isSolid))
        shading flat
        colormap(gca,[1 1 1; 0.15 0.15 0.15])
        caxis([0 1])
        hold on
        origin  = T*[floor(nCells/2);floor(nCells/2)];
        corners = T*([0 1 1 0 0; 0 0 1 1 0] + floor(nCells/2));
        plot(corners(1,:),corners(2,:),'r-','LineWidth',1.2)
        for k = 1:2
            tip = origin + 1.3*T(:,k);
            plot([origin(1),tip(1)],[origin(2),tip(2)],'-','Color',[0 0.45 0.75],'LineWidth',1.5)
            text(tip(1),tip(2),sprintf(' \\theta_%d = %.1f^\\circ',k,theta(k)),'Color',[0 0.45 0.75],'FontSize',8)
        end
        axis equal off
        title({sprintf('a = %.2f, \\xi = %.2f, \\rho = %.2f',geometry(j,1),xi,rhoValues(i)), ...
            sprintf('\\theta_1 = %.1f^\\circ, \\theta_2 = %.1f^\\circ, \\theta_2-\\theta_1 = %.1f^\\circ', ...
            theta(1),theta(2),theta(2)-theta(1))},'FontWeight','normal')
    end
end
end