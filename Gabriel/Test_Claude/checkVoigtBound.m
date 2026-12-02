function report = checkVoigtBound(file,settings,tolerance)
if nargin < 1 || isempty(file)
    file = fullfile('latticeDataset','dataset.mat');
end
if nargin < 2 || isempty(settings)
    settings = latticeSettings();
end
if nargin < 3 || isempty(tolerance)
    tolerance = 1e-6;
end
d       = load(file);
nDim    = size(d.tensors,1);
Msolid  = isotropicMandel(settings.material,nDim);
Mvoid   = settings.material.voidRatio*Msolid;
nSample = size(d.data,1);
ratio   = zeros(nSample,1);
for k = 1:nSample
    rho      = d.data(k,1);
    M        = toMandel(d.tensors(:,:,:,:,k));
    bound    = rho*Msolid + (1-rho)*Mvoid;
    ratio(k) = max(eig((M+M')/2,(bound+bound')/2));
end
interior  = find(d.data(:,1) > 1e-9 & d.data(:,1) < 1-1e-9);
[~,order] = sort(ratio(interior),'descend');
top = interior(order(1:min(10,numel(order))));
report.nViolations = nnz(ratio > 1 + tolerance);
report.maxRatio    = max(ratio);
report.closest     = table(d.data(top,1),d.data(top,2),d.data(top,3),ratio(top), ...
    'VariableNames',{'rho','a','b','ratioToVoigt'});
report.ratio       = ratio;
fprintf('Voigt bound violations: %d of %d samples (tolerance %.0e)\n',report.nViolations,nSample,tolerance);
fprintf('Largest ratio C_h / Voigt bound: %.6f (rho = 0 and rho = 1 are homogeneous and sit exactly at 1)\n',report.maxRatio);
disp('Samples closest to the bound with 0 < rho < 1:')
disp(report.closest)
figure
scatter(d.data(:,1),ratio,8,abs(d.data(:,2)),'filled')
yline(1,'r--','Voigt bound')
grid on
colorbar
xlabel('\rho')
ylabel('max generalized eigenvalue of (C^h, Voigt)')
title('Each sample must stay below 1; color = |a|')
end

function M = isotropicMandel(material,nDim)
mu     = material.E/(2*(1+material.nu));
kappa  = material.E/(nDim*(1-(nDim-1)*material.nu));
lambda = kappa - (2/nDim)*mu;
M      = toMandel(2*mu*eye4D(nDim) + lambda*kronEye(nDim));
end