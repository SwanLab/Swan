function study = convergenceStudySettings()
study.fixed       = 'rho';
study.strategies  = {'Mapped','Adapted','Reduced'};
study.divUnit     = [80,120,160,240];
study.voidRatio   = [];
study.voidDivUnit = 160;
study.rho         = [0.2,0.5];
study.geometry    = [0 1; 0 3; 0.7 2; 0.9 1; 0.9 3];
end