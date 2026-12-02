function rotations = computeLatticeRotation(p)
if nargin < 1 || isempty(p)
    p = latticeRotationSettings();
end
rotations = arrayfun(@(xi) computeRotation(p,xi),p.xi(:)','UniformOutput',false);
rotations = [rotations{:}];
save(p.outputFile,'rotations');
fprintf('Saved %s\n',p.outputFile);
end

function r = computeRotation(p,xi)
s = latticeSettings();
s.motif.type        = p.motif;
s.motif.aspectRatio = xi;
g        = LatticeDatasetGenerator(s);
[C0,rho] = g.computeHomogenizationAtScale(g.computeScales(p.rho),p.referenceParams);
r.xi         = xi;
r.rhoNominal = p.rho;
r.rho        = rho;
r.params     = p.referenceParams;
r.theta      = p.theta;
r.C0         = C0;
r.C          = rotateTensor(C0,p.theta);
r.Csolid     = g.computeHomogenizationAtScale(0,p.referenceParams);
fprintf('xi = %g: rho measured %.4f\n',xi,rho);
end