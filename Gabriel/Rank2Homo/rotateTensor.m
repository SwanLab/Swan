function Cr = rotateTensor(C,theta)
n  = size(C,1);
Cr = zeros([n n n n numel(theta)]);
for k = 1:numel(theta)
    Q  = [cos(theta(k)) -sin(theta(k)); sin(theta(k)) cos(theta(k))];
    Q4 = kron(kron(Q,Q),kron(Q,Q));
    Cr(:,:,:,:,k) = reshape(Q4*reshape(C,[],1),n,n,n,n);
end
end