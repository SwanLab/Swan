function p = latticeRotationSettings()
p.rho             = 0.8;
p.xi              = [1 2];
p.theta           = linspace(0,pi,181);
p.referenceParams = [0 1];
p.motif           = 'Rectangle';
p.components      = ["C1111","C2222","C1122","C1212"];
p.componentLabels = ["C_{11}","C_{22}","C_{12}","C_{33}"];
p.outputFile      = 'latticeRotation.mat';
p.normalization   = 'solid';
end