function plotLatticeFields(fields,names,limits)
if nargin < 3
    limits = cell(size(fields));
end
for iField = 1:numel(fields)
    field  = fields{iField};
    values = squeeze(field.project('P0').fValues);
    plotFieldPatch(field.mesh.connec,field.mesh.coord,values,names{iField},limits{iField});
end
end