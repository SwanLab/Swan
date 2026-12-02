function selected = plotSelectedCompliance(file,keywords,maxIter,fileName)
if nargin < 1 || isempty(file)
    file = 'complianceHistories_parallelogram.mat';
end
if nargin < 2 || isempty(keywords)
    keywords = {'SIMP','square turn','parallelogram'};
end
if nargin < 3 || isempty(maxIter)
    maxIter = 1000;
end
if nargin < 4 || isempty(fileName)
    fileName = 'compliance_selected';
end
v      = load(file);
labels = {v.result.label};
selected = [];
for k = 1:numel(keywords)
    idx = find(contains(labels,keywords{k}),1,'last');
    if isempty(idx)
        error('plotSelectedCompliance:CaseNotFound','No case containing "%s" in %s.',keywords{k},file);
    end
    J = v.result(idx).compliance(:);
    J = J(1:min(numel(J),maxIter+1));
    selected = [selected; struct('label',v.result(idx).label,'compliance',J,'final',J(end))];
    fprintf('%-70s J(%d) = %.4g\n',v.result(idx).label,numel(J)-1,J(end));
end
plotComplianceHistories(selected,[fileName,'.png'],true);
plotComplianceHistories(selected,[fileName,'_physical.png'],false);
end