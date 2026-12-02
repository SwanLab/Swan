function result = appendComplianceHistory(result,tutorial,label)
t = tutorial();
k = numel(result) + 1;
result(k).label      = label;
result(k).compliance = t.getComplianceHistory();
result(k).final      = result(k).compliance(end);
end