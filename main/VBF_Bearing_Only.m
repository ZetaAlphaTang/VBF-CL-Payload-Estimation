function Estimates = VBF_Bearing_Only(bearing, origin, acceleration, F, G, x, P, Q, cfg, p)

Estimates = nan(6,size(bearing,2));
U = eye(9);
mu = zeros(9,1);
for i = 1:size(bearing,2)
    u = acceleration(:,max(1,i-1));
    [x, P, U, mu] = VBF_without_CL_step(x,P,U,mu,F,G,u,Q, ...
        bearing(:,i),origin(:,i),i,cfg,p);
    assert(all(isfinite(x)) && max(abs(x))<=1e6);
    Estimates(:,i) = x;
end
end
