function report = validateSidesLattice(settings)
if nargin < 1 || isempty(settings)
    settings = latticeSidesSettings();
end
sidesGenerator = SidesLatticeDatasetGenerator(settings);
xiSettings     = settings;
xiGenerator    = XiLatticeDatasetGenerator(xiSettings);
mU = settings.hole.mU;
a  = 0.3;
m1 = 0.8;
m2 = 0.5;
relative = @(A,B) norm(A(:)-B(:))/max(norm(B(:)),eps);

[C,rho] = sidesGenerator.computeHomogenizationAt(a,[m1 m2]);
scale   = sqrt(m1*m2);
[xiMin,xiMax] = XiLatticeDatasetGenerator.computeXiBounds(scale,mU);
t       = (atan2(m1,m2)-xiMin)/(xiMax-xiMin);
[Cxi,rhoXi] = xiGenerator.computeHomogenizationAtScale(scale,[a,t]);
report.regressionXi = relative(C,Cxi);
report.rhoXi        = abs(rho-rhoXi);

Cswap = sidesGenerator.computeHomogenizationAt(a,[m2 m1]);
report.swapSides = relative(C,TensorSymmetry.swapAxes(Cswap));

Cmirror = sidesGenerator.computeHomogenizationAt(-a,[m1 m2]);
report.mirrorA = relative(C,TensorSymmetry.reflect(Cmirror,2));

report.rhoNominal  = SidesLatticeDatasetGenerator.computeRho(m1,m2);
report.rhoMeasured = rho;

[Csolid,rhoSolid] = sidesGenerator.computeHomogenizationAt(a,[0 0.5]);
report.solidRho   = rhoSolid;
report.solidC1111 = Csolid(1,1,1,1);

[Csquare,~] = sidesGenerator.computeHomogenizationAt(0,[0.6 0.6]);
report.squareIsotropy = abs(Csquare(1,1,1,1)-Csquare(2,2,2,2))/Csquare(1,1,1,1);

disp(report)
end