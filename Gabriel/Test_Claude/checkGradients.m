function err = checkGradients(obj,h,seed,direction)

if nargin < 2 || isempty(h)
    h = 1e-5;
end
if nargin < 3 || isempty(seed)
    seed = 1;
end
if nargin < 4 || isempty(direction)
    direction = 'smooth';
end

rng(seed);

x0     = obj.designVariable.fun.fValues;
fields = obj.designVariable.fields;
sizes  = cellfun(@(f) numel(f.fValues),fields);
offset = [0,cumsum(sizes(:)')];

obj.cost.computeFunctionAndGradient(obj.designVariable);
obj.constraint.computeFunctionAndGradient(obj.designVariable);
gJ = obj.cost.gradient;
gG = obj.constraint.gradient;

err = zeros(numel(fields),2);

for i = 1:numel(fields)

    d = zeros(size(x0));
    d(offset(i)+1:offset(i+1)) = obj.createTestDirection(direction);

    obj.designVariable.update(x0 + h*d);
    obj.cost.computeFunctionAndGradient(obj.designVariable);
    obj.constraint.computeFunctionAndGradient(obj.designVariable);
    Jp = obj.cost.value;
    Gp = obj.constraint.value;

    obj.designVariable.update(x0 - h*d);
    obj.cost.computeFunctionAndGradient(obj.designVariable);
    obj.constraint.computeFunctionAndGradient(obj.designVariable);
    Jm = obj.cost.value;
    Gm = obj.constraint.value;

    fdJ = (Jp - Jm)/(2*h);
    fdG = (Gp - Gm)/(2*h);
    anJ = gJ'*d;
    anG = gG'*d;

    err(i,:) = [abs(fdJ-anJ)/max(abs(anJ),eps), ...
        abs(fdG-anG)/max(abs(anG),eps)];

end

obj.designVariable.update(x0);
obj.cost.computeFunctionAndGradient(obj.designVariable);
obj.constraint.computeFunctionAndGradient(obj.designVariable);

disp(table(err(:,1),err(:,2),'RowNames',{'m1','m2','a'}, ...
    'VariableNames',{'cost','volume'}))

end

function d = createTestDirection(obj,direction)

x  = obj.mesh.coord(:,1);
y  = obj.mesh.coord(:,2);
Lx = max(x) - min(x);
Ly = max(y) - min(y);

switch direction
    case 'random'
        d = rand(obj.mesh.nnodes,1) - 0.5;
    case 'smooth'
        d = zeros(obj.mesh.nnodes,1);
        for k = 1:3
            c = rand(1,4) - 0.5;
            d = d + c(1)*sin(k*pi*x/Lx).*sin(k*pi*y/Ly) ...
                + c(2)*cos(k*pi*x/Lx).*cos(k*pi*y/Ly) ...
                + c(3)*sin(k*pi*x/Lx).*cos(k*pi*y/Ly) ...
                + c(4)*cos(k*pi*x/Lx).*sin(k*pi*y/Ly);
        end
    otherwise
        error('checkGradients:UnknownDirection','Unknown direction %s.',direction);
end

end