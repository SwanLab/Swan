% VMS on ALL variables (theta, w, Q), one tau per variable, see the header of
% TutorialPlateKirchhoffTriSS (case 'vms') and risultati-vms-tutte.md.
%   tauTheta = cTheta h^2/D,  tauW = cW h^4/D,  tauQ = cQ D/h^2
% Results of the Python prototype (09/12): with P1 shear, [0.1 0.1 0] gives
% eW O(h^2), eTheta O(h), eTau O(h^1.5); any cQ > 0 makes eTau stall.
% With P0 shear nothing changes w.r.t. 'residual' (locking plateau).

clear; close all; clc

% ------------------------------------------------------------------ INPUT
nElemSide  = [2 4 8 16 32 64];         % squares per side, h = 1/nElemSide
shearOrder = 'P1';                % 'P1' (equal order, recommended) or 'P0'
cases = [0.1  0    0;             % [cTheta cW cQ]: only theta'
         0.1  0.1  0;             % theta' + w'
         0.1  0.1  0.01;          % all three
         0.1  0.1  0.1];
% -------------------------------------------------------------------------

T = TutorialPlateKirchhoffTriSS_all.vmsStudy(nElemSide + 1, cases, shearOrder, true);

% Fields for one case, e.g.:
% obj = TutorialPlateKirchhoffTriSS(16 + 1, true, 2, 'P1');
% obj.solveCase('vms', [0.1 0.1 0]);
% obj.plotResults('vms P1, c = [0.1 0.1 0]');
