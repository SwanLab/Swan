function plotFieldPatch(connec,coord,values,name,limits)
figure
patch('Faces',connec,'Vertices',coord,'FaceVertexCData',values(:), ...
    'FaceColor','flat','EdgeColor','none');
axis equal off
colormap(parula)
cb = colorbar;
cb.Label.String = name;
if nargin >= 5 && ~isempty(limits)
    caxis(limits)
end
title(sprintf('%s: min %.3f, max %.3f',name,min(values),max(values)))
end