function plotQuarterTurnMicrostructures(cases,rhoValues,nCells,resolution)
if nargin < 1 || isempty(cases)
    cases = [0 0 0.5; 0.25 0 0.5; 0.5 0 0.5; 0.75 0 0.5; 1 0 0.5; 0 0 0.8; 1 0 0.2; 0.5 0.5 0.5; 0.25 0.5 0.8];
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
mU     = latticeXiSettings().hole.mU;
nRho   = numel(rhoValues);
nCases = size(cases,1);
z      = linspace(0,nCells,nCells*resolution+1);
[Z1,Z2] = ndgrid(z,z);
figure('Color','w')
tiledlayout(nRho,nCases,'TileSpacing','compact','Padding','compact')
for i = 1:nRho
    rho = rhoValues(i);
    [xiMin,xiMax] = XiLatticeDatasetGenerator.computeXiBounds(sqrt(1-rho),mU);
    for j = 1:nCases
        a  = cases(j,1);
        s  = cases(j,2);
        xi = xiMin + cases(j,3)*(xiMax-xiMin);
        m1 = sqrt((1-rho)*tan(xi));
        m2 = sqrt((1-rho)/tan(xi));
        T  = computeTurn(a)*computeBoost(s);
        isHole = abs(Z1-floor(Z1)-0.5) < m1/2 & abs(Z2-floor(Z2)-0.5) < m2/2;
        X = T(1,1)*Z1 + T(1,2)*Z2;
        Y = T(2,1)*Z1 + T(2,2)*Z2;
        theta   = atan2d(T(2,:),T(1,:));
        opening = mod(theta(2)-theta(1),180);
        nexttile
        pcolor(X,Y,double(~isHole))
        shading flat
        colormap(gca,[1 1 1; 0.15 0.15 0.15])
        clim([0 1])
        hold on
        corners = T*([0 1 1 0 0; 0 0 1 1 0] + floor(nCells/2));
        plot(corners(1,:),corners(2,:),'r-','LineWidth',1.2)
        axis equal off
        title({sprintf('a = %.2f, s = %.2f, \\xi = %.2f, \\rho = %.2f',a,s,xi,rho), ...
            sprintf('\\theta_1 = %.1f^\\circ, \\theta_2 = %.1f^\\circ, opening = %.1f^\\circ, det T = %.4f', ...
            theta(1),theta(2),opening,det(T))},'FontWeight','normal','FontSize',7)
    end
end
end

function T = computeTurn(a)
T = [1-a,-a;a,1-a]/sqrt((1-a)^2+a^2);
end

function T = computeBoost(s)
T = [1,s;s,1]/sqrt(1-s^2);
end