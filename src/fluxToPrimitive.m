function state = fluxToPrimitive(F, gamma, gasConstant)
%FLUXTOPRIMITIVE Recover the supersonic primitive state from x-fluxes.
%
%   The energy relation produces a supersonic and a subsonic density root.
%   This space-marching solver deliberately selects the supersonic root.

if size(F,1) ~= 4
    error('fluxToPrimitive:InvalidFluxSize', ...
        'F must be a 4-by-N Euler x-flux array.');
end
if any(~isfinite(F(:))) || any(F(1,:) <= 0)
    error('fluxToPrimitive:InvalidFlux', ...
        'Flux values must be finite and the streamwise mass flux positive.');
end

F1 = F(1,:);
F2 = F(2,:);
F3 = F(3,:);
F4 = F(4,:);

A = F3.^2./(2*F1) - F4;
B = gamma/(gamma-1)*F1.*F2;
C = -(gamma+1)/(2*(gamma-1))*F1.^3;

if any(abs(A) < eps(max(abs(F4),1)))
    error('fluxToPrimitive:DegenerateEnergyEquation', ...
        'The density quadratic is degenerate.');
end

discriminant = B.^2 - 4*A.*C;
discriminantScale = B.^2 + abs(4*A.*C) + eps;
if any(discriminant < -1.0e-11*discriminantScale)
    error('fluxToPrimitive:ComplexDensity', ...
        'The flux state gives a negative density discriminant.');
end
discriminant = max(discriminant,0);

% The plus-square-root branch is the supersonic solution for positive
% streamwise mass flux in this formulation.
rho = (-B + sqrt(discriminant))./(2*A);
u = F1./rho;
v = F3./F1;
p = F2 - F1.*u;
T = p./(rho*gasConstant);
soundSpeed = sqrt(gamma*gasConstant*T);
Mach = sqrt(u.^2 + v.^2)./soundSpeed;

if any(~isfinite([rho,u,v,p,T,Mach])) || ...
        any(rho <= 0) || any(p <= 0) || any(T <= 0)
    error('fluxToPrimitive:NonphysicalState', ...
        'Flux decoding produced a nonphysical primitive state.');
end

state.rho = rho;
state.u = u;
state.v = v;
state.p = p;
state.T = T;
state.Mach = Mach;
state.flowAngle = atan2(v,u);
end
