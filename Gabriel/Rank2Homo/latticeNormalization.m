function [factors,labels] = latticeNormalization(Csolid,components,names,mode)
nC      = size(components,1);
factors = ones(nC,1);
labels  = string(names(:));
if strcmp(mode,'none')
    return
end
solid = arrayfun(@(k) Csolid(components(k,1),components(k,2),components(k,3),components(k,4)),(1:nC)');
[~,iRef] = max(abs(solid));
isZero   = abs(solid) < 1e-12*abs(solid(iRef));
factors(~isZero) = solid(~isZero);
factors(isZero)  = solid(iRef);
labels(~isZero)  = labels(~isZero) + " / " + labels(~isZero) + "^{s}";
labels(isZero)   = labels(isZero) + " / " + labels(iRef) + "^{s}";
end