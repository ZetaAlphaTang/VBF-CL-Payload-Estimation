function Rnom = nominal_covariance(obs,cfg,k)
sp2=cfg.nominal.uavPositionVariance;
sc2=cfg.nominal.cableVariance;
sb2=cfg.nominal.angularVariance;
b=obs.bearing(:,k);
l=cfg.cableLength;
Rnom=sp2*eye(3)+sc2*(b*b')+l^2*sb2*(eye(3)-b*b');
end
