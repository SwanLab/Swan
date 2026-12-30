%% Placa con agujero en Swan: mismo caso que la validacion hecha en Ansys
%
%  Placa de 300 x 105 mm, espesor 0,64 mm, agujero centrado de 15,87 mm (conector).
%  Traccion de 100 MPa en el borde derecho (6720 N).
%  Referencias: 309 MPa a mano y 311,0 MPa en Ansys (tercera malla).
%
%  Para ejecutarlo: abrir este archivo en MATLAB y pulsar Run.
%  Los resultados se guardan en la carpeta resultados_placa.
%
%  Swan 2D trabaja en tension plana y con espesor unidad. Por eso se aplica
%  la tension (100 N/mm2) y la fuerza total se multiplica al final por 0,64.

clear; close all; clc

%% 0. Rutas: solo la carpeta src de esta copia de Swan
raiz = fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(raiz,'src')));
salida = fullfile(raiz,'resultados_placa');
if ~exist(salida,'dir'), mkdir(salida); end
registro = fullfile(salida,'resultados.txt');
if exist(registro,'file'), delete(registro); end
diary(registro);
fprintf('MATLAB %s\n', version);

%% 1. Datos (mm, N, MPa)
L  = 300;          % largo
W  = 105;          % ancho
d  = 15.87;        % diametro del agujero
t  = 0.64;         % espesor, solo para pasar a newtons
E  = 73000;        % modulo de Young, el mismo que en Ansys
nu = 0.33;         % Poisson, el mismo que en Ansys
S  = 100;          % tension aplicada

aMano = 309;       % MPa, calculo a mano
ansys = 311.0;     % MPa, tercera malla de Ansys

mallas = [20 40 80];   % divisiones por sector (hay 4 sectores alrededor del agujero)

%% 2. Resolver con cada malla
fprintf('\n%8s %10s %14s %12s %12s %14s\n', ...
    'Malla','Nodos','Smax [MPa]','vs 309','vs Ansys','u max [mm]');

for n = mallas

    % Malla de Swan: rectangulo con agujero, centrado en (0,0)
    malla = createRectangularMeshWithHole(d/2, L/2,-L/2, W/2,-W/2, n,n, 0,0,'Circle');
    x = malla.coord(:,1);
    y = malla.coord(:,2);
    tol = 1e-6;

    % Material elastico e isotropo (igual que en Tutorial02FEMElasticity)
    fE  = ConstantFunction.create(E,  malla);
    fNu = ConstantFunction.create(nu, malla);
    mu     = LameParametersConverter.computeShearFromYoungAndPoisson(fE,fNu);
    lambda = LameParametersConverter.computeLambdaFromYoungAndPoisson(fE,fNu,2);
    I4  = ConstantFunction.create(eye4D(2),   malla);
    IxI = ConstantFunction.create(kronEye(2), malla);
    material = 2*Expand(mu,4).*I4 + Expand(lambda,4).*IxI;

    % Sujeciones: borde izquierdo con X = 0 y una esquina con Y = 0
    d1.domain = @(c) abs(c(:,1) + L/2) < tol;
    d1.direction = 1;   d1.value = 0;
    d2.domain = @(c) abs(c(:,1) + L/2) < tol & abs(c(:,2) + W/2) < tol;
    d2.direction = 2;   d2.value = 0;

    % Fuerza en el borde derecho. A cada nodo le toca la mitad de sus dos tramos
    der  = abs(x - L/2) < tol;
    iDer = find(der);
    [yOrd, orden] = sort(y(iDer));
    tramo  = diff(yOrd);
    ancho  = ([tramo; 0] + [0; tramo])/2;
    fNodo  = zeros(numel(iDer),1);
    fNodo(orden) = S*ancho;

    p.domain = @(c) abs(c(:,1) - L/2) < tol;
    p.direction = 1;    p.value = fNodo;

    b.mesh = malla;
    b.dirichletFun = [DirichletCondition(malla,d1), DirichletCondition(malla,d2)];
    b.pointloadFun = TractionLoad(malla,p,'DIRAC');
    b.periodicFun  = [];

    % Problema elastico
    s.mesh = malla;
    s.scale = 'MACRO';
    s.dim = '2D';
    s.material = material;
    s.boundaryConditions = BoundaryConditions(b);
    s.solverType = 'REDUCED';
    s.solverMode = 'DISP';
    s.solverCase = DirectSolver();
    fem = ElasticProblem(s);
    fem.solve();

    % Tension en las esquinas de cada elemento y media en cada nodo
    esquinas = [-1 1 1 -1; -1 -1 1 1];
    sig = fem.stressFun.evaluate(esquinas);             % 2 x 2 x 4 x elementos
    nod = reshape(malla.connec', [], 1);
    veces = accumarray(nod, 1);
    sxx = accumarray(nod, reshape(sig(1,1,:,:),[],1)) ./ veces;
    syy = accumarray(nod, reshape(sig(2,2,:,:),[],1)) ./ veces;
    sxy = accumarray(nod, reshape(sig(1,2,:,:),[],1)) ./ veces;
    s1  = (sxx+syy)/2 + sqrt(((sxx-syy)/2).^2 + sxy.^2); % principal maxima

    [sMax, iMax] = max(s1);
    u    = fem.uFun.fValues;
    uMax = max(sqrt(sum(u.^2,2)));

    fprintf('%8d %10d %14.1f %11.1f%% %11.1f%% %14.3f\n', n, malla.nnodes, ...
        sMax, 100*(sMax/aMano-1), 100*(sMax/ansys-1), uMax);
end

%% 3. Comprobar el equilibrio (con la ultima malla)
iIzq = find(abs(x + L/2) < tol);
[yOrd, orden] = sort(y(iIzq));
sIzq = sxx(iIzq);  sIzq = sIzq(orden);
fIzq = t*sum((sIzq(1:end-1)+sIzq(2:end))/2 .* diff(yOrd));
fprintf('\nFuerza aplicada en el borde derecho:  %8.1f N\n',  t*sum(fNodo));
fprintf('Fuerza que llega al borde izquierdo:  %8.1f N\n', fIzq);
fprintf('Posicion del maximo: x = %.2f mm, y = %.2f mm\n', x(iMax), y(iMax));
diary off

%% 4. Dibujo
figure('Color','w');
patch('Vertices',malla.coord,'Faces',malla.connec,'FaceVertexCData',s1, ...
      'FaceColor','interp','EdgeColor','none');
axis equal tight; colorbar;
xlabel('x [mm]'); ylabel('y [mm]');
title(sprintf('Swan: tension principal maxima, %.1f MPa', sMax));
hold on; plot(x(iMax), y(iMax), 'kx', 'MarkerSize', 10, 'LineWidth', 2);
exportgraphics(gcf, fullfile(salida,'placa_swan.png'), 'Resolution', 200);
