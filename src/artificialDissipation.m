function D = artificialDissipation(Q,p,cfg)
% Pressure-switch second-difference dissipation in computational space.
% This is numerical shock stabilization, not physical viscosity.

D = zeros(size(Q));

px = abs(p(2:end-1,3:end)-2*p(2:end-1,2:end-1)+p(2:end-1,1:end-2)) ...
    ./max(abs(p(2:end-1,3:end))+2*abs(p(2:end-1,2:end-1)) ...
    +abs(p(2:end-1,1:end-2)),eps);
py = abs(p(3:end,2:end-1)-2*p(2:end-1,2:end-1)+p(1:end-2,2:end-1)) ...
    ./max(abs(p(3:end,2:end-1))+2*abs(p(2:end-1,2:end-1)) ...
    +abs(p(1:end-2,2:end-1)),eps);

for k = 1:4
    q = Q(:,:,k);
    d2x = q(2:end-1,3:end)-2*q(2:end-1,2:end-1)+q(2:end-1,1:end-2);
    d2y = q(3:end,2:end-1)-2*q(2:end-1,2:end-1)+q(1:end-2,2:end-1);
    D(2:end-1,2:end-1,k) = ...
        cfg.artificialViscosityXi*px.*d2x + ...
        cfg.artificialViscosityEta*py.*d2y;
end
end
