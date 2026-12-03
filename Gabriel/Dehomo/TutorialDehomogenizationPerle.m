classdef TutorialDehomogenizationPerle < handle
    properties (Access = public)
        levelSet
        volumeFraction
    end
    properties (Access = private)
        designFile
        caseName
        epsilon
        elementsPerCell
        mU
    end
    properties (Access = private)
        design
        mesh
        fields
        m1
        m2
        theta
    end
    methods (Access = public)
        function obj = TutorialDehomogenizationPerle(changes)
            obj.init();
            if nargin > 0
                obj.applyChanges(changes);
            end
            obj.createName();
            obj.loadDesign();
            obj.createMesh();
            obj.interpolateFields();
            obj.computeSides();
            obj.computeAngle();
            obj.computeLevelSet();
            obj.computeVolumeFraction();
            obj.plotLattice();
        end
    end
    methods (Access = private)
        function init(obj)
            obj.designFile      = 'design_perle_rho_xiBar_a_full.mat';
            obj.epsilon         = 0.5;
            obj.elementsPerCell = 16;
            obj.mU              = 0.99;
        end
        function applyChanges(obj,changes)
            names = fieldnames(changes);
            for i = 1:numel(names)
                obj.(names{i}) = changes.(names{i});
            end
        end
        function createName(obj)
            [~,name]     = fileparts(obj.designFile);
            obj.caseName = erase(name,'design_');
        end
        function loadDesign(obj)
            obj.design = load(obj.designFile);
        end
        function createMesh(obj)
            coord      = obj.design.coord;
            domainSize = max(coord) - min(coord);
            nDiv       = round(domainSize/obj.epsilon)*obj.elementsPerCell;
            obj.mesh   = TriangleMesh(domainSize(1),domainSize(2),nDiv(1),nDiv(2));
        end
        function interpolateFields(obj)
            coord = obj.design.coord;
            x     = obj.mesh.coord;
            names = unique([obj.design.inputNames,{'rho'}]);
            for i = 1:numel(names)
                F = scatteredInterpolant(coord(:,1),coord(:,2),obj.design.(names{i}),'linear','nearest');
                obj.fields.(names{i}) = F(x(:,1),x(:,2));
            end
        end
        function computeSides(obj)
            if isfield(obj.fields,'m1')
                obj.m1 = obj.fields.m1;
                obj.m2 = obj.fields.m2;
            else
                hole   = 1 - obj.fields.rho;
                chiMin = atan(hole/obj.mU^2);
                chiMax = atan(obj.mU^2./hole);
                chi    = chiMin + obj.fields.xiBar.*(chiMax - chiMin);
                obj.m1 = sqrt(hole.*tan(chi));
                obj.m2 = sqrt(hole./tan(chi));
            end
        end
        function computeAngle(obj)
            if isfield(obj.fields,'a')
                obj.theta = atan(obj.fields.a);
            else
                obj.theta = obj.fields.theta;
            end
        end
        function computeLevelSet(obj)
            y    = obj.mesh.coord/obj.epsilon;
            xi   = y - floor(y) - 0.5;
            c    = cos(obj.theta);
            s    = sin(obj.theta);
            phi1 =  c.*xi(:,1) + s.*xi(:,2);
            phi2 = -s.*xi(:,1) + c.*xi(:,2);
            term1 = abs(phi1)./(obj.m1/2);
            term2 = abs(phi2)./(obj.m2/2);
            term1(obj.isThinWall(obj.m1)) = 0;
            term2(obj.isThinWall(obj.m2)) = 0;
            psi  = max(term1,term2) - 1;
            psi(isnan(psi)) = 1;
            obj.levelSet = psi;
        end
        function is = isThinWall(obj,m)
            is = (1 - m)*obj.elementsPerCell < 1;
        end
        function computeVolumeFraction(obj)
            obj.volumeFraction = mean(obj.levelSet > 0);
            fprintf('%s: epsilon %.3g, lattice volume fraction %.4f, design volume fraction %.4f\n', ...
                obj.caseName,obj.epsilon,obj.volumeFraction,mean(obj.design.rho));
        end
        function plotLattice(obj)
            figure('Color','w');
            patch('Faces',obj.mesh.connec,'Vertices',obj.mesh.coord,'FaceVertexCData',double(obj.levelSet > 0), ...
                'FaceColor','interp','EdgeColor','none');
            axis equal
            axis off
            colormap(gca,flipud(gray));
            caxis([0,1]);
            title(strrep(obj.caseName,'_',' '));
            print(gcf,sprintf('%s_dehomogenized_eps%s.png',obj.caseName,strrep(num2str(obj.epsilon),'.','p')),'-dpng','-r300');
        end
    end
end