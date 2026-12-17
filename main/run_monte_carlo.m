function [X,A] = run_monte_carlo(s)
n = numel(s.seeds);
N = numel(s.cfg.t);
X = nan(6,N,14,n,2);
A = nan(3,N,n,2);
cfg = s.cfg;
biased = cfg;
fields = fieldnames(s.fixedBias);
for i = 1:numel(fields)
    biased.sensor.(fields{i}) = s.fixedBias.(fields{i});
end
for i = 1:n
    rng(s.seeds(i),'twister');
    obs = generate_simulation(cfg);
    cfg.initialization.position = obs.pUav(:,1);
    cfg.initialization.bearing = obs.bearing(:,1);
    biased.initialization = cfg.initialization;
    X(:,:,:,i,1) = ablation_estimators(obs,cfg,s.p,s.q);
    A(:,:,i,1) = obs.paeInput;

    rng(s.seeds(i),'twister');
    obs = generate_simulation(biased);
    X(:,:,:,i,2) = ablation_estimators(obs,biased,s.p,s.q);
    A(:,:,i,2) = obs.paeInput;
end
end
