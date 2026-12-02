function plotFieldsFromFigures(names,limits)
if nargin < 2
    limits = cell(size(names));
end
patches = findobj('Type','patch','FaceAlpha','flat');
for iField = 1:numel(names)
    p = patches(arrayfun(@(p) strcmp(p.Parent.Title.String,['Field ',num2str(iField)]),patches));
    if numel(p) ~= 1
        error('plotFieldsFromFigures:FieldNotFound','Field %d figure not found.',iField);
    end
    plotFieldPatch(p.Faces,p.Vertices,p.FaceVertexAlphaData,names{iField},limits{iField});
end
end