% InitTraining Data  (STILL ONGOING)
clc; clear;

%% INPUTS

% MESH
s.meshSource = 'Imported';        % Generated / Imported
s.meshFile   = 'Auxetic_mesh3D';  % Just for imported mesh
s.ndim       = 3; 
 
% MATERIAL 
s.inclusionType = 'Void';         % Void / Weak
s.young         = 1;           
s.poisson       = 1/3;         
 
% TRAINING 
s.method        = 'Multiscale';        % Multiscale / EIFEM
s.nSubdomains   = [3 3 3];        % Just for EIFEM
s.domainIndices = [2 2 3];        % Just for EIFEM     
s.basisType     = 'Continuous';   % Continuous / Discontinuous
s.coarseOrder   = 1;
s.dirac         = true;

%% COMPUTE
training = TrainingPreconditioning(s);
results  = training.compute();