% Collects the sweep in N run with PerimeterExample.m (outTag = '_sweepE_n<nx>' for fixed eps = 0.05,
% '_sweepR_n<nx>' for fixed eps/h = 7.5; nx = 150 is shared) and plots error, iterations and time.

root  = fullfile(fileparts(fileparts(mfilename('fullpath'))),'Output');
cases = {'Circle','Ellipse'};
nxs   = [50 100 150 200 300];
fams  = {'_sweepE_n','_sweepR_n'}; famName = {'\epsilon = 0.05','\epsilon/h = 7.5'};
mk    = {'o-','s--'};
fig = figure('Position',[0 0 1600 380]);
T = {};
for c = 1:numel(cases)
    for f = 1:numel(fams)
        r = nan(numel(nxs),6);
        for i = 1:numel(nxs)
            tag = [fams{f} num2str(nxs(i))];
            if nxs(i) == 150, tag = ['_sweepE_n' num2str(nxs(i))]; end
            file = fullfile(root,[cases{c} tag],'history.mat');
            if ~exist(file,'file'), continue; end
            H = load(file);
            nIt = numel(H.per)-1;
            r(i,:) = [abs(H.per(end)-H.perStar)/H.perStar, H.err(end), nIt, sum(H.nCP)/nIt, H.time, H.eps];
            T(end+1,:) = {cases{c}, famName{f}, nxs(i), H.eps, H.per(end), H.perStar, H.err(end), nIt, sum(H.nCP)/nIt, H.time}; %#ok<SAGROW>
        end
        N = (nxs+1).^2;
        lab = sprintf('%s, %s',cases{c},famName{f});
        subplot(1,4,1); loglog(N,r(:,1),mk{f},'DisplayName',lab); hold on
        subplot(1,4,2); loglog(N,r(:,2),mk{f},'DisplayName',lab); hold on
        subplot(1,4,3); semilogx(N,r(:,4),mk{f},'DisplayName',lab); hold on
        subplot(1,4,4); loglog(N,r(:,5),mk{f},'DisplayName',lab); hold on
    end
end
ttl = {'Perimeter error |Per_h - Per^*|/Per^*','Shape error |\chi \Delta \chi^*|/V','Inner CP iterations per outer step','Total time (s)'};
for p = 1:4
    subplot(1,4,p); grid on; xlabel('number of nodes N'); title(ttl{p});
end
subplot(1,4,1); legend('Location','southwest','FontSize',7);
exportgraphics(fig,fullfile(root,'sweep.png'),'Resolution',120);
Ttab = cell2table(T,'VariableNames',{'case','family','nx','eps','Per','PerStar','shapeErr','outerIts','innerPerOuter','time'});
disp(Ttab);
writetable(Ttab,fullfile(root,'sweep.csv'));
