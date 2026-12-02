function slices = computeLatticeSlices(p)
if nargin < 1 || isempty(p)
    p = latticeSlicesSettings();
end
slices = loadSlices(p.outputFile);
for xi = p.xi(:)'
    if any(arrayfun(@(sl) abs(sl.xi-xi) < 1e-12 && abs(sl.rhoNominal-p.rho) < 1e-12,slices))
        fprintf('xi = %g, rho = %g already in %s\n',xi,p.rho,p.outputFile);
        continue
    end
    slices = [slices,computeSlice(p,xi)]; %#ok<AGROW>
    save(p.outputFile,'slices');
end
end

function slices = loadSlices(file)
slices = struct('xi',{},'rhoNominal',{},'scale',{},'a',{},'b',{},'rho',{},'C',{},'Csolid',{},'settings',{});
if isfile(file)
    d = load(file,'slices');
    slices = d.slices;
end
end

function slice = computeSlice(p,xi)
s = latticeSettings();
s.motif.type        = p.motif;
s.motif.aspectRatio = xi;
[A,B]  = ndgrid(p.a,p.b);
params = [A(:),B(:)];
n      = size(params,1);
generator = LatticeDatasetGenerator(s);
scale  = generator.computeScales(p.rho);
C      = zeros(2,2,2,2,n);
rho    = zeros(n,1);
if p.nWorkers > 0 && isempty(gcp('nocreate'))
    parpool(p.nWorkers);
end
tStart = tic;
parfor (k = 1:n,p.nWorkers)
    g = LatticeDatasetGenerator(s);
    [Ck,rk] = g.computeHomogenizationAtScale(scale,params(k,:));
    C(:,:,:,:,k) = Ck;
    rho(k) = rk;
    fprintf('xi %g | a %.3f | b %.3f | rho %.4f\n',xi,params(k,1),params(k,2),rk);
end
fprintf('xi = %g: %d points in %.1f min\n',xi,n,toc(tStart)/60);
slice.xi         = xi;
slice.rhoNominal = p.rho;
slice.scale      = scale;
slice.a          = p.a;
slice.b          = p.b;
slice.rho        = reshape(rho,size(A));
slice.C          = reshape(C,[2 2 2 2 size(A)]);
slice.Csolid     = generator.computeHomogenizationAtScale(0,params(1,:));
slice.settings   = s;
end