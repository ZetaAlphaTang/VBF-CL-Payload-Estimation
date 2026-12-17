function [X, P, U, mu] = VBF_without_CL_step( ...
    X, P, U, mu, F, G, u, Q, bearing, origin, k, cfg, p)

Xpred = X;
Ppred = P;
if k > 1
    Xpred = F*X + G*u;
    Ppred = F*P*F' + Q;
end
Ppred = (Ppred+Ppred')/2;
LP = chol(p.predictionScale*Ppred,'lower');

Uref = eye(9);
U0 = (1-p.covarianceMemory)*Uref + p.covarianceMemory*U;
mu0 = p.meanMemory*mu;
X = Xpred + mu0(1:6);
P = Ppred;
g = bearing/norm(bearing);
Pi = eye(3)-g*g';
H = [Pi, zeros(3)];
z = Pi*origin;

rhat = norm(Xpred(1:3)-origin);
sigma2 = p.measurementScale*cfg.vb.rScale*( ...
    cfg.nominal.uavPositionVariance+rhat^2*cfg.nominal.angularVariance);
sigma2 = cfg.bearingOnly.measurementMultiplier*sigma2;
sigma2 = max(sigma2,cfg.epsilon);
Rnom = sigma2*Pi+cfg.epsilon*(g*g');
LR = chol((Rnom+Rnom')/2,'lower');
L = blkdiag(LP,LR);
I = eye(6);

J = blkdiag(I,Pi);
U0 = J*U0*J'+blkdiag(zeros(6),g*g');
U0 = (U0+U0')/2;
mu0 = J*mu0;

nu0 = 10 + p.covarianceStrength;
kappa = p.meanStrength + 1;
D0 = nu0*U0;
Aw = L\[I; -H];
for iter = 1:p.iterations
    residual = [X-Xpred; z-H*X];
    dx = L\(residual-mu0);
    D = D0 + Aw*P*Aw' + (p.meanStrength/kappa)*(dx*dx');
    D(1:6,7:9) = D(1:6,7:9)*Pi;
    D(7:9,1:6) = D(1:6,7:9)';
    D(7:9,7:9) = Pi*D(7:9,7:9)*Pi+nu0*(g*g');
    mu = mu0 + (residual-mu0)/kappa;
    mu(7:9) = Pi*mu(7:9);
    U = (D+D')/(2*(nu0+1));
    Omega = L*U*L';

    PEP = Omega(1:6,1:6);
    C = Omega(1:6,7:end);
    R = Omega(7:end,7:end);
    B = PEP*H' + C;
    S = H*B + C'*H' + R;
    S = (S+S')/2;
    K = (B/S)*Pi;
    Xprior = Xpred + mu(1:6);
    X = Xprior + K*(z-H*Xprior-mu(7:end));
    M = [I-K*H, -K];
    P = M*Omega*M';
    P = (P+P')/2;
end
end
