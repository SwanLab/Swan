nList = [5 9 17 33 65];
for n = nList
    s.nNodes  = n;
    s.support = 'SS';
    s.model   = 'uncoupled';
    s.cTheta  = NaN;
    s.cQ      = 0;
    s.cW      = 1;
    e = TutorialPlateKirchhoffTriSS(s).errors;
    fprintf('h = %.4f  ePhi = %.3e  eThetaL2 = %.3e  eQ = %.3e  eW = %.3e\n', ...
            e.h, e.ePhi, e.eThetaL2, e.eQ, e.eW);
end
