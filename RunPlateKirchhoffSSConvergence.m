% Convergence study: simply supported Kirchhoff plate, bi-sinusoidal load,
% mixed form on triangles (theta, w P1 / shear P0), see TutorialPlateKirchhoffTriSS.
%
% Cases on every mesh:
%   galerkin             no stabilization (only for small meshes: singular, pinv)
%   residual (bubble c)  Alex's term with tauStab = 1/L from the cubic bubble
%   bubble               exact condensation of the same bubble
%   residual, c          Alex's term with tauStab = c h^2 / D, for every c in cList
%
% Output: one line per case in the Command Window, the convergence rates
% between the two finest meshes, and two figures (E, eTau, eW vs h; E vs c).

clear; close all; clc

% ------------------------------------------------------------------ INPUT
nElemSide = [4 8 16 32 64];
nList = nElemSide + 1;               % nodes per side of UnitTriangleMesh, h = 1/(n-1)
cList = [0.01 0.03 0.1 0.3 1];     % tauStab = c h^2 / D
% -------------------------------------------------------------------------

T = TutorialPlateKirchhoffTriSS.convergenceStudy(nList, cList, true);

% Fields and solution plot for one case on one mesh, e.g.:
% obj = TutorialPlateKirchhoffTriSS(17);
% obj.solveCase('residual', 0.3);
% obj.plotResults('residual, c = 0.3');
