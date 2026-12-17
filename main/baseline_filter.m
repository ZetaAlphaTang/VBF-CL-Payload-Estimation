function X=baseline_filter(obs,cfg,use_pae,kind)
[x,P,Q,F,G]=initial_conditions(cfg);
N=numel(obs.t);
X=nan(6,N);
if strcmp(kind,'SHF')
    R=regularize_cov(cfg.baseline.shfRScale*nominal_covariance(obs,cfg,1),cfg.epsilon);
else
    s=cfg.nominal.angularVariance+cfg.nominal.uavPositionVariance/cfg.initialRange^2;
    R=regularize_cov(cfg.baseline.ekfRScale*s*eye(3),cfg.epsilon);
end
for k=1:N
    if k==1
        xp=x;
        Pp=P;
    else
        u=zeros(3,1);
        if use_pae, u=obs.paeInput(:,k-1); end
        xp=F*x+G*u;
        Pp=F*P*F'+Q;
    end
    if strcmp(kind,'SHF')
        [z,H]=linearized_measurement(obs,k);
        innovation=z-H*xp;
        if k>1
            if cfg.shf.rho==1
                weight=1/k;
            else
                weight=(1-cfg.shf.rho)/(1-cfg.shf.rho^k);
            end
            R=(1-weight)*R+weight*(innovation*innovation'-H*Pp*H');
            R=regularize_cov(R,cfg.epsilon);
        end
    else
        r=xp(1:3)-obs.pUav(:,k);
        distance=norm(r);
        assert(distance>0 && isfinite(distance));
        b=r/distance;
        H=[(eye(3)-b*b')/distance,zeros(3)];
        innovation=obs.bearing(:,k)-b;
    end
    K=Pp*H'/(H*Pp*H'+R);
    x=xp+K*innovation;
    P=(eye(6)-K*H)*Pp;
    assert(all(isfinite(x)) && all(isfinite(P),'all'));
    X(:,k)=x;
end
end
