function s = perlePDEOptimizerSettings()
s                = perleOptimizerSettings();
s.etaStar        = 0.6;
s.initialDensity = 0.99;
s.filterRadius   = 3;
end