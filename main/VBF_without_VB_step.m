function [X, P] = VBF_without_VB_step(X, P, F, G, u, Q, LR, z, k, p)

if k > 1
    X = F*X + G*u;
    P = F*P*F' + Q;
end
P = (P+P')/2;
LP = chol(p.predictionScale*P,'lower');

Uref = eye(9);
H = [eye(3), zeros(3)];
L = blkdiag(LP,LR);
Omega = L*Uref*L';
PEP = Omega(1:6,1:6);
C = Omega(1:6,7:end);
R = Omega(7:end,7:end);
B = PEP*H' + C;
S = H*B + C'*H' + R;
S = (S+S')/2;
K = B/S;
Xprior = X + zeros(6,1);
X = Xprior + K*(z-H*Xprior-zeros(3,1));
M = [eye(6)-K*H, -K];
P = M*Omega*M';
P = (P+P')/2;
end
