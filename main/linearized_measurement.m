function [z,H]=linearized_measurement(obs,k)
z=obs.pUav(:,k)+obs.length(k)*obs.bearing(:,k);
H=[eye(3),zeros(3)];
end
