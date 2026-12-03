function result = compareDesignCompliance(files,labels,s)
files = listFiles(files);
if nargin < 2 || isempty(labels)
    labels = cellfun(@fileLabel,files,'UniformOutput',false);
end
if nargin < 3
    s = struct();
end
s = completeSettings(s);
result = struct('label',{},'compliance',{},'final',{},'file',{});
for k = 1:numel(files)
    J = readComplianceHistory(files{k});
    if isempty(J)
        fprintf('Skipped %s: no field compliance, J or result\n',files{k});
        continue
    end
    result(end+1) = struct('label',labels{k},'compliance',J(:),'final',J(end),'file',files{k}); %#ok<AGROW>
end
if isempty(result)
    error('compareDesignCompliance:NoCases','None of the %d files has a compliance history.',numel(files));
end
printSummary(result,s.referenceIndex);
plotHistories(result,s);
plotFinalValues(result,s);
end

function files = listFiles(files)
if (ischar(files) || isstring(files)) && isfolder(files)
    d = dir(fullfile(files,'**','design_*.mat'));
    files = fullfile({d.folder},{d.name});
end
files = cellstr(files);
if isempty(files)
    error('compareDesignCompliance:NoFiles','No design_*.mat files found.');
end
fprintf('%d files\n',numel(files));
end

function label = fileLabel(file)
[~,name] = fileparts(file);
label = strrep(erase(name,'design_'),'_',' ');
end

function s = completeSettings(s)
defaults = struct('volumeFraction',0.3,'referenceIndex',1,'fileName','','yScale','log');
names = fieldnames(defaults);
for k = 1:numel(names)
    if ~isfield(s,names{k})
        s.(names{k}) = defaults.(names{k});
    end
end
end

function J = readComplianceHistory(file)
d = load(file);
if isfield(d,'compliance')
    J = d.compliance;
elseif isfield(d,'J')
    J = d.J;
elseif isfield(d,'result')
    J = d.result(1).compliance;
else
    J = [];
end
end

function printSummary(result,referenceIndex)
label      = string({result.label})';
final      = [result.final]';
twiceFinal = 2*final;
iterations = arrayfun(@(r) numel(r.compliance)-1,result)';
lastStep   = arrayfun(@(r) relativeLastChange(r.compliance),result)';
reference  = final(referenceIndex);
difference = 100*(final-reference)/reference;
[~,name,extension] = cellfun(@fileparts,{result.file},'UniformOutput',false);
file       = string(strcat(name,extension))';
disp(table(label,final,twiceFinal,iterations,difference,lastStep,file, ...
    'VariableNames',{'case','J','2J','iterations','vs reference (%)','change last 50 it (%)','file'}));
end

function c = relativeLastChange(J)
n = min(50,numel(J)-1);
c = 100*(J(end)-J(end-n))/J(end-n);
end

function plotHistories(result,s)
figure('Color','w');
hold on
for k = 1:numel(result)
    J = result(k).compliance;
    plot(0:numel(J)-1,J,'LineWidth',1.6, ...
        'DisplayName',sprintf('%s (final %.4g, %d iterations)',result(k).label,J(end),numel(J)-1));
end
set(gca,'YScale',s.yScale);
grid on
xlabel('Iteration','Interpreter','latex');
ylabel('Compliance $\frac{1}{2}\int_\Omega \varepsilon : C : \varepsilon \, d\Omega$','Interpreter','latex');
legend('Location','northeast','Interpreter','none');
title(sprintf('Volume fraction %.2f',s.volumeFraction),'Interpreter','latex');
saveFigure(s.fileName,'histories');
end

function plotFinalValues(result,s)
figure('Color','w');
final = [result.final];
bar(categorical(1:numel(result),1:numel(result),{result.label}),final);
yline(final(s.referenceIndex),'--','LineWidth',1.2);
text(1:numel(final),final,compose('%.4g',final),'HorizontalAlignment','center','VerticalAlignment','bottom');
ylim([0.95*min(final),1.03*max(final)]);
grid on
ylabel('Final compliance $\frac{1}{2}\int_\Omega \varepsilon : C : \varepsilon \, d\Omega$','Interpreter','latex');
title(sprintf('Volume fraction %.2f',s.volumeFraction),'Interpreter','latex');
saveFigure(s.fileName,'final');
end

function saveFigure(fileName,suffix)
if ~isempty(fileName)
    print(gcf,sprintf('%s_%s.png',fileName,suffix),'-dpng','-r300');
end
end