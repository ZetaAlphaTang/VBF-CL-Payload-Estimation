function X = run_filter(obs,cfg,use_pae)
[x,P,Q,F,G] = initial_conditions(cfg);
N=numel(obs.t); X=zeros(6,N);
for k=1:N
    if k==1
        xp=x; Pp=P;
    else
        u=zeros(3,1);
        if use_pae, u=obs.paeInput(:,k-1); end
        xp=F*x+G*u;
        Pp=regularize_cov(F*P*F'+Q,cfg.epsilon);
    end
    [z,H]=linearized_measurement(obs,k);
    R=regularize_cov(cfg.baseline.plkfRScale*nominal_covariance(obs,cfg,k),cfg.epsilon);
    [x,P]=gaussian_update(xp,Pp,z,H,R,cfg.epsilon);
    X(:,k)=x;
    assert(all(isfinite(x)) && all(isfinite(P),'all'));
end
end
