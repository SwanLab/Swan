function saveDesign(obj,fileName)
rho = obj.filter.compute(obj.designVariable.fun,2).fValues;
design.coord  = obj.mesh.coord;
design.connec = obj.mesh.connec;
design.rho    = rho;
design.a      = zeros(size(rho));
design.xi     = pi/4*ones(size(rho));
design.mU     = latticeXiSettings().hole.mU;
save(fileName,'-struct','design');
end