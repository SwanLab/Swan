function report = checkQuarterTurnSidesDataset(file,rhoMin)
if nargin < 1 || isempty(file)
    file = fullfile('latticeSidesQuarterTurnDataset','dataset.mat');
end
if nargin < 2 || isempty(rhoMin)
    rhoMin = 0.05;
end
v     = load(file);
d.m1  = round(v.data(:,v.columns == "m1"),10);
d.m2  = round(v.data(:,v.columns == "m2"),10);
d.a   = round(v.data(:,v.columns == "a"),10);
d.rho = v.data(:,v.columns == "rho");
d.t   = d.m2;
d.C   = v.tensors;
n     = numel(d.a);
aValues = unique(d.a);
fprintf('%s: %d samples, %d values of a, %d of m1, %d of m2\n',file,n,numel(aValues),numel(unique(d.m1)),numel(unique(d.m2)));
fprintf('a from %.4f to %.4f, rho from %.4f to %.4f\n',min(d.a),max(d.a),min(d.rho),max(d.rho));
fprintf('Largest difference between rho and 1 - m1 m2: %.3e\n',max(abs(d.rho-(1-d.m1.*d.m2))));
minEig = computeMinEigenvalue(d.C);
fprintf('Smallest eigenvalue of the tensor for rho > %g: %.3e\n\n',rhoMin,min(minEig(d.rho > rhoMin)));
isStart = d.a == 0;
partner = findRows([d.m2(isStart),d.m1(isStart),ones(nnz(isStart),1)],d);
report.seam = compare('a = 0 with (m1,m2) against a = 1 with (m2,m1)',d.C(:,:,:,:,isStart),d.C(:,:,:,:,partner),d,find(isStart),rhoMin);
theta   = atan2d(d.a,1-d.a);
mirror  = sind(90-theta)./(sind(90-theta)+cosd(90-theta));
[~,iA]  = min(abs(mirror-aValues'),[],2);
partner = findRows([d.m2,d.m1,aValues(iA)],d);
report.mirror = compare('mirror in y, (m1,m2,wall angle) against (m2,m1,90 - wall angle)',d.C,reflect(d.C(:,:,:,:,partner)),d,(1:n)',rhoMin);
base    = findRows([d.m1,d.m2,zeros(n,1)],d);
turned  = turnTensor(d.C(:,:,:,:,base),d.a);
report.turn = compare('cell turned by T(a) against tensor of a = 0 turned by T(a)',d.C,turned,d,(1:n)',rhoMin);
perA    = zeros(numel(aValues),1);
for k = 1:numel(aValues)
    rows    = d.a == aValues(k) & d.rho > rhoMin;
    perA(k) = relativeDifference(d.C(:,:,:,:,rows),turned(:,:,:,:,rows));
end
report.turnPerA = table(aValues,perA,'VariableNames',{'a','relativeDifference'});
disp(report.turnPerA)
end

function rows = findRows(keys,d)
[found,rows] = ismember(round(keys,10),[d.m1,d.m2,d.a],'rows');
if ~all(found)
    error('checkQuarterTurnSidesDataset:MissingSample','%d samples have no partner in the dataset.',nnz(~found));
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
fprintf('%s\n   global %.3e | worst sample %.3e at rho %.3f, a %.3f, m2 %.3f\n\n',name,result.global,worst,result.worst);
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