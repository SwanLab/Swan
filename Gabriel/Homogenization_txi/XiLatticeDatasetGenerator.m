classdef XiLatticeDatasetGenerator < handle

    properties (Access = private)
        generator
        transformation
        meshSettings
        motifSettings
        hole
        homogenizer
    end

    methods (Access = public)

        function obj = XiLatticeDatasetGenerator(cParams)
            obj.generator      = LatticeDatasetGenerator(cParams);
            % obj.transformation = BoostTransformation();
            obj.transformation = createLatticeTransformation(cParams);
            obj.meshSettings   = cParams.mesh;
            obj.motifSettings  = cParams.motif;
            obj.hole           = cParams.hole;
            obj.homogenizer    = MicroHomogenizer(cParams.material);
        end

        function [C,rho,xi] = computeHomogenizationAt(obj,rho,a,t)
            [C,rho,xi] = obj.computeHomogenizationAtScale(obj.computeScales(rho),[a,t]);
        end

        function [C,rho,xi] = computeHomogenizationAtScale(obj,scales,params)
            a            = params(1);
            t            = params(2);
            T            = obj.transformation.compute(params);
            periodicCell = obj.createCell(T);
            mesh         = periodicCell.mesh;
            nScales      = numel(scales);
            C            = zeros([repmat(mesh.ndim,1,4),nScales]);
            rho          = zeros(nScales,1);
            xi           = obj.computeXi(scales,t);
            for i = 1:nScales
                if scales(i) == 0 || isinf(scales(i))
                    % [C(:,:,:,:,i),rho(i)] = obj.generator.computeHomogenizationAtScale(scales(i),[a,1]);
                    [C(:,:,:,:,i),rho(i)] = obj.generator.computeHomogenizationAtScale(scales(i),[0,1]);
                else
                    motif  = obj.createMotif(xi(i));
                    dens   = motif.computeDensity(mesh,T,scales(i));
                    rho(i) = motif.computeVolumeFraction(mesh,dens);
                    C(:,:,:,:,i) = obj.homogenizer.compute(periodicCell,dens);
                end
            end
        end

        function xi = computeXi(obj,scales,t)
            [xiMin,xiMax] = XiLatticeDatasetGenerator.computeXiBounds(scales,obj.hole.mU);
            xi = xiMin + t*(xiMax-xiMin);
        end

        function scales = computeScales(obj,rhoValues)
            scales = obj.generator.computeScales(rhoValues);
        end

        function div = computeDivisions(obj,params)
            T       = obj.transformation.compute(params);
            [~,div] = PeriodicCell.discretize(T,obj.meshSettings.divUnit,obj.meshSettings.strategy);
        end

        function [X,Y,isSolid,T] = sampleMicrostructure(obj,scale,params,nCells,resolution)
            T       = obj.transformation.compute(params);
            motif   = obj.createMotif(obj.computeXi(scale,params(2)));
            s       = linspace(0,nCells,resolution*nCells+1);
            [S1,S2] = ndgrid(s,s);
            x       = T*[S1(:)';S2(:)'];
            phi     = motif.evaluateLevelSet(x,T,scale);
            X       = reshape(x(1,:),size(S1));
            Y       = reshape(x(2,:),size(S1));
            isSolid = reshape(phi > 0,size(S1));
        end

        function sym = getSymmetry(obj,name)
            sym = obj.transformation.getSymmetry(name);
        end

        function y = tensorToVector(obj,C)
            y = obj.generator.tensorToVector(C);
        end

        function names = getComponentNames(obj)
            names = obj.generator.getComponentNames();
        end

    end

    methods (Static, Access = public)

        function [xiMin,xiMax] = computeXiBounds(scales,mU)
            holeArea      = scales(:).^2;
            isHomogeneous = holeArea == 0 | isinf(holeArea);
            holeArea(isHomogeneous) = 0;
            xiMin = atan(holeArea/mU^2);
            xiMax = atan(mU^2./holeArea);
        end

    end

    methods (Access = private)

        function c = createCell(obj,T)
            s   = obj.meshSettings;
            s.T = T;
            c   = PeriodicCell(s);
        end

        function motif = createMotif(obj,xi)
            s             = obj.motifSettings;
            s.type        = 'Rectangle';
            s.aspectRatio = sqrt(tan(xi));
            motif         = CellMotif(s);
        end

    end

end