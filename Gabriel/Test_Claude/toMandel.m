function M = toMandel(C)
pairs = voigtPairs(size(C,1));
n = size(pairs,1);
w = ones(n,1);
w(pairs(:,1) ~= pairs(:,2)) = sqrt(2);
M = zeros(n);
for I = 1:n
    for J = 1:n
        M(I,J) = w(I)*w(J)*C(pairs(I,1),pairs(I,2),pairs(J,1),pairs(J,2));
    end
end
end