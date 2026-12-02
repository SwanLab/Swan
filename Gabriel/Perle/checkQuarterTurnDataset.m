function report = checkQuarterTurnDataset(file,turnFile,rhoMin)
if nargin < 1 || isempty(file)
    file = fullfile('latticeQuarterTurnDataset','dataset.mat');
end
if nargin < 2 || isempty(turnFile)
    turnFile = fullfile('latticeSquareTurnDataset','dataset.mat');
end
if nargin < 3 || isempty(rhoMin)
    rhoMin = 0.05;
end
d   = readDataset(file);
n   = numel(d.a);
fprintf('%s: %d samples, %d values of a, %d of t, %d of rho\n',file,n,numel(unique(d.a)),numel(unique(d.t)),numel(unique(d.r)));
fprintf('rho from %.4f to %.4f, a from %g to %g\n',min(d.rho),max(d.rho),min(d.a),max(d.a));
minEig = computeMinEigenvalue(d.C);
fprintf('Smallest eigenvalue of the tensor for rho > %g: %.3e\n\n',rhoMin,min(minEig(d.rho > rhoMin)));
isStart = d.a == 0;
partner = findRows([d.r(isStart),ones(nnz(isStart),1),round(1-d.t(isStart),10)],d);
report.seam = compare('a = 0 with t against a = 1 with 1-t',d.C(:,:,:,:,isStart),d.C(:,:,:,:,partner),d,find(isStart),rhoMin);
partner = findRows([d.r,round(1-d.a,10),round(1-d.t,10)],d);
report.mirror = compare('mirror in y, (a,t) against (1-a,1-t)',d.C,reflect(d.C(:,:,:,:,partner)),d,(1:n)',rhoMin);
base    = findRows([d.r,zeros(n,1),d.t],d);
turned  = turnTensor(d.C(:,:,:,:,base),d.a);
report.turn = compare('cell turned by T(a) against tensor of a = 0 turned by T(a)',d.C,turned,d,(1:n)',rhoMin);
aValues = unique(d.a);
perA    = zeros(numel(aValues),1);
for k = 1:numel(aValues)
    rows    = d.a == aValues(k) & d.rho > rhoMin;
    perA(k) = relativeDifference(d.C(:,:,:,:,rows),turned(:,:,:,:,rows));
end
report.turnPerA = table(aValues,perA,'VariableNames',{'a','relativeDifference'});
disp(report.turnPerA)
if isfile(turnFile)
    o       = readDataset(turnFile);
    pairs   = [0 0; 0.5 1];
    for k = 1:size(pairs,1)
        rows    = find(d.a == pairs(k,1));
        partner = findRows([d.r(rows),pairs(k,2)*ones(numel(rows),1),d.t(rows)],o);
        name    = sprintf('new a = %g against square turn dataset a = %g',pairs(k,1),pairs(k,2));
        report.(sprintf('turnDataset%d',k)) = compare(name,d.C(:,:,:,:,rows),o.C(:,:,:,:,partner),d,rows,rhoMin);
    end
else
    fprintf('%s not found, comparison with the square turn dataset skipped\n',turnFile);
end
end

function d = readDataset(file)
v     = load(file);
d.rho = v.data(:,v.columns == "rho");
d.a   = round(v.data(:,v.columns == "a"),10);
d.t   = round(v.t(:),10);
d.r   = round(v.rhoNominal(:),10);
d.C   = v.tensors;
end

function rows = findRows(keys,d)
[found,rows] = ismember(round(keys,10),[d.r,d.a,d.t],'rows');
if ~all(found)
    error('checkQuarterTurnDataset:MissingSample','%d samples have no partner in the dataset.',nnz(~found));
end
end

function result = compare(name,C1,C2,d,rows,rhoMin)
keep      = d.rho(rows) > rhoMin;
rows      = rows(keep);
C1        = C1(:,:,:,:,keep);
C2        = C2(:,:,:,:,keep);
perSample = squeeze(sqrt(sum((C1-C2).^2,1:4)./sum(C2.^2,1:4)));
[worst,i] = max(perSample);
result.name   = name;
result.global = relativeDifference(C1,C2);
result.max    = worst;
result.worst  = [d.rho(rows(i)),d.a(rows(i)),d.t(rows(i))];
fprintf('%s\n   global %.3e | worst sample %.3e at rho %.3f, a %.3f, t %.2f\n\n',name,result.global,worst,result.worst);
end

function e = relativeDifference(C1,C2)
e = sqrt(sum((C1(:)-C2(:)).^2)/sum(C2(:).^2));
end

function Cr = reflect(C)
Cr = C;
for i = 1:2
    for j = 1:2
        for k = 1:2
            for l = 1:2
                Cr(i,j,k,l,:) = (-1)^nnz([i j k l] == 2)*C(i,j,k,l,:);
            end
        end
    end
end
end

function Cr = turnTensor(C,a)
n  = numel(a);
k  = 1./sqrt((1-a).^2+a.^2);
T  = zeros(2,2,n);
T(1,1,:) = k.*(1-a);
T(1,2,:) = -k.*a;
T(2,1,:) = k.*a;
T(2,2,:) = k.*(1-a);
Cr = zeros(size(C));
for i = 1:2
    for j = 1:2
        for m = 1:2
            for l = 1:2
                acc = zeros(n,1);
                for p = 1:2
                    for q = 1:2
                        for r = 1:2
                            for s = 1:2
                                acc = acc + squeeze(T(i,p,:)).*squeeze(T(j,q,:)).*squeeze(T(m,r,:)).*squeeze(T(l,s,:)).*squeeze(C(p,q,r,s,:));
                            end
                        end
                    end
                end
                Cr(i,j,m,l,:) = acc;
            end
        end
    end
end
end

function e = computeMinEigenvalue(C)
n = size(C,5);
e = zeros(n,1);
for k = 1:n
    M    = [C(1,1,1,1,k) C(1,1,2,2,k) C(1,1,1,2,k); C(1,1,2,2,k) C(2,2,2,2,k) C(2,2,1,2,k); C(1,1,1,2,k) C(2,2,1,2,k) C(1,2,1,2,k)];
    e(k) = min(eig((M+M')/2));
end
end