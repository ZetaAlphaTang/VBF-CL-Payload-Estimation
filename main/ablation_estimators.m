function X = ablation_estimators(obs,cfg,p,q)
[x0,P0,Qnom,F,G] = initial_conditions(cfg);
Q = q*Qnom;
N = numel(obs.t);
LRsequence = zeros(3,3,N);
for k = 1:N
    Rnom = nominal_covariance(obs,cfg,k);
    R0 = regularize_cov(cfg.vb.rScale*Rnom,cfg.epsilon);
    LRsequence(:,:,k) = chol(p.measurementScale*R0,'lower');
end
pseudoPosition = obs.pUav + obs.length.*obs.bearing;
X = nan(6,N,14);
for method = 1:6
    if method == 3
        X(:,:,3) = VBF_Bearing_Only(obs.bearing,obs.pUav,obs.paeInput,F,G,x0,P0,Q,cfg,p);
        continue
    end
    x = x0;
    P = P0;
    U = eye(9);
    mu = zeros(9,1);
    input = obs.paeInput;
    z = pseudoPosition;
    if method == 2
        input(:) = 0;
    elseif method >= 5
        z = z + cfg.lengthBias_m(method-4)*obs.bearing;
    end
    for i = 1:N
        u = input(:,max(1,i-1));
        LR = LRsequence(:,:,i);
        if method == 4
            [x,P] = VBF_without_VB_step(x,P,F,G,u,Q,LR,z(:,i),i,p);
        else
            [x,P,U,mu] = VBF_CL_step(x,P,U,mu,F,G,u,Q,LR,z(:,i),i,p);
        end
        assert(all(isfinite(x)) && max(abs(x))<=1e6);
        X(:,i,method) = x;
    end
end

b0 = cfg.initialization.bearing;
X(:,:,7) = Bisgaard_UKF(obs.bearing,obs.pUav,obs.pUav,obs.accelerationUav, ...
    cfg.dt,obs.length,1:N,b0);
X(:,:,8) = PCMPC_EKF(obs.bearing,obs.pUav,obs.pUav,obs.attitude, ...
    obs.thrust,cfg.dt,obs.length,cfg.mUav,1:N,b0);
cfg.vb.qScale = cfg.vb.qScale*q;
X(:,:,9) = baseline_filter(obs,cfg,true,'EKF');
X(:,:,10) = baseline_filter(obs,cfg,false,'EKF');
X(:,:,11) = run_filter(obs,cfg,true);
X(:,:,12) = run_filter(obs,cfg,false);
X(:,:,13) = baseline_filter(obs,cfg,true,'SHF');
X(:,:,14) = baseline_filter(obs,cfg,false,'SHF');
end
