function [F, G] = primitiveToFlux(state, gamma)
%PRIMITIVETOFLUX Convert primitive variables to 2-D Euler flux vectors.
%
%   State fields rho, u, v, and p may be scalars or equally sized arrays.
%   The returned arrays have one grid point per column.

rho = state.rho(:).';
u = state.u(:).';
v = state.v(:).';
p = state.p(:).';

if ~(isequal(size(rho),size(u),size(v),size(p)))
    error('primitiveToFlux:SizeMismatch', ...
        'rho, u, v, and p must have the same number of elements.');
end
if any(~isfinite([rho,u,v,p])) || any(rho <= 0) || any(p <= 0)
    error('primitiveToFlux:NonphysicalState', ...
        'Primitive variables must be finite with positive rho and p.');
end

kineticEnergy = 0.5*rho.*(u.^2 + v.^2);
enthalpyFluxFactor = gamma/(gamma-1)*p + kineticEnergy;

F = [rho.*u; ...
     rho.*u.^2 + p; ...
     rho.*u.*v; ...
     enthalpyFluxFactor.*u];

G = [rho.*v; ...
     rho.*u.*v; ...
     rho.*v.^2 + p; ...
     enthalpyFluxFactor.*v];
end
