classdef PlotterMultiField < handle
    properties (Access = private)
        patchHandles
    end
    properties (Access = private)
        designVariable
    end
    methods (Access = public)
        function obj = PlotterMultiField(cParams)
            obj.designVariable = cParams.designVariable;
            obj.createFigures();
        end
        function plot(obj)
            fields = obj.designVariable.fields;
            for i = 1:numel(fields)
                funp0  = fields{i}.project('P0');
                values = squeeze(funp0.fValues);
                set(obj.patchHandles{i},'FaceVertexCData',values);
            end
        end
    end
    methods (Access = private)
        function createFigures(obj)
            fields = obj.designVariable.fields;
            obj.patchHandles = cell(numel(fields),1);
            for i = 1:numel(fields)
                mesh = fields{i}.mesh;
                figure;
                set(gcf,'Pointer','arrow','NumberTitle','off');
                hold on
                axis off
                axis equal
                obj.patchHandles{i} = patch('Faces',mesh.connec,'Vertices',mesh.coord, ...
                    'FaceVertexCData',zeros(size(mesh.connec,1),1),'FaceColor','flat','EdgeColor','none');
                colormap(gca,parula);
                colorbar;
                title(['Field ',num2str(i)]);
            end
        end
    end
end