function plotDesignFile(designFile,prefix)
if nargin < 2
    prefix = '';
end
d = load(designFile);
toElement = @(nodal) mean(nodal(d.connec),2);
[xiMin,xiMax] = XiLatticeDatasetGenerator.computeXiBounds(sqrt(1-d.rho(:)),d.mU);
xiLimits = [min(xiMin),max(xiMax)];
fields = {d.rho,'\rho',[0,1]; d.a,'a',max(abs(d.a(:)))*[-1,1]; d.xi,'\xi',xiLimits};
if isfield(d,'m1')
    fields = [fields; {d.m1,'m_1',[0,1]; d.m2,'m_2',[0,1]}];
end
if isfield(d,'t')
    fields = [fields; {d.t,'t',[0,1]}];
end
if isfield(d,'s')
    fields = [fields; {d.s,'s',[-0.8,0.8]}];
end
if isfield(d,'alpha')
    fields = [fields; {d.alpha,'\alpha',[-pi/2,pi/2]}];
end
for k = 1:size(fields,1)
    plotFieldPatch(d.connec,d.coord,toElement(fields{k,1}),fields{k,2},fields{k,3});
    if ~isempty(prefix)
        name = regexprep(fields{k,2},'[\\_{}]','');
        print(gcf,sprintf('%s_%s.png',prefix,name),'-dpng','-r300');
    end
end
end