function direction = plotWallDirection(designFile,transformation,rhoMin,fileName)
if nargin < 2 || isempty(transformation)
    transformation = QuarterTurnTransformation();
end
if nargin < 3 || isempty(rhoMin)
    rhoMin = 0.05;
end
if nargin < 4
    fileName = '';
end
d = load(designFile);
n = numel(d.a);
direction = zeros(n,1);
for k = 1:n
    T            = transformation.compute(d.a(k));
    wall         = atan2d(T(2,1),T(1,1));
    direction(k) = mod(wall+45,90)-45;
end
toElement = @(nodal) mean(nodal(d.connec),2);
values    = direction;
values(d.rho(:) < rhoMin) = NaN;
plotFieldPatch(d.connec,d.coord,toElement(values),'wall direction from x (degrees)',[-45,45]);
if ~isempty(fileName)
    print(gcf,[fileName,'.png'],'-dpng','-r300');
end
end