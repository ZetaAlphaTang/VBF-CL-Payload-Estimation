function [X, P, U, mu] = VBF_CL_step( ...
    X, P, U, mu, F, G, u, Q, LR, z, k, p)

Xpred = X;
Ppred = P;
if k > 1
    Xpred = F*X + G*u;
    Ppred = F*P*F' + Q;
end
Ppred = (Ppred + Ppred')/2;

H = [eye(3), zeros(3)];
I = eye(6);
L = blkdiag(chol(p.predictionScale*Ppred,'lower'), LR);
Uref = eye(9);

U0 = (1-p.covarianceMemory)*Uref + p.covarianceMemory*U;
mu0 = p.meanMemory*mu;
X = Xpred + mu0(1:6);
P = Ppred;
nu0 = 10 + p.covarianceStrength;
nu = nu0 + 1;
kappa = p.meanStrength + 1;
D0 = nu0*U0;
Aw = L\[I; -H];
for iter = 1:p.iterations
    residual = [X-Xpred; z-H*X];
    delta = L\(residual-mu0);
    D = D0 + Aw*P*Aw' + (p.meanStrength/kappa)*(delta*delta');
    mu = mu0 + (residual-mu0)/kappa;

    U = (D+D')/(2*nu);
    Omega = (L*U)*L';
    PEP = Omega(1:6,1:6);
    C = Omega(1:6,7:9);
    R = Omega(7:9,7:9);

    B = PEP*H' + C;
    S = H*B + C'*H' + R;
    S = (S+S')/2;
    K = B/S;
    Xprior = Xpred + mu(1:6);
    e = z - H*Xprior - mu(7:9);
    X = Xprior + K*e;
    M = [I-K*H, -K];
    P = M*Omega*M';
    P = (P+P')/2;
end
end
