function dehomogenizer = runQuarterTurnDehomo(designFile,method,epsilon,elementsPerCell)
if nargin < 2 || isempty(method)
    method = 'simple';
end
if nargin < 3 || isempty(epsilon)
    epsilon = 0.5;
end
if nargin < 4 || isempty(elementsPerCell)
    elementsPerCell = 16;
end
s.designFile      = designFile;
s.epsilon         = epsilon;
s.elementsPerCell = elementsPerCell;
s.transformation  = QuarterTurnTransformation();
s.parameterNames  = {'a'};
switch method
    case 'simple'
        dehomogenizer = LatticeDehomogenizer(s);
    case 'mapped'
        dehomogenizer = MappedLatticeDehomogenizer(s);
    otherwise
        error('runQuarterTurnDehomo:UnknownMethod','Unknown method: %s',method);
end
[~,name] = fileparts(designFile);
fileName = sprintf('%s_dehomo_%s_eps%s.png',strrep(name,'design_',''),method,strrep(num2str(epsilon),'.','p'));
plotLatticeBW(dehomogenizer,false,fileName);
fprintf('%s, epsilon = %g: volume fraction %.4f, design %.4f, representable %.4f\n',method,epsilon, ...
    dehomogenizer.computeVolumeFraction(),dehomogenizer.computeTargetVolumeFraction(),dehomogenizer.computeRepresentableVolumeFraction());
end