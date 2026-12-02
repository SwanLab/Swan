function p = latticeSlicesSettings()
p.rho        = 0.8;
p.xi         = [1 2];
p.a          = linspace(0,0.75,7);
p.b          = exp(linspace(-log(3),log(3),13));
p.motif      = 'Rectangle';
p.components      = ["C1111","C2222","C1122","C1212"];
p.componentLabels = ["C_{11}","C_{22}","C_{12}","C_{33}"];
p.mirror          = false;
p.bScale          = 'linear';
p.normalization = 'solid';
p.nWorkers   = 4;
p.outputFile = 'latticeSlices.mat';
end