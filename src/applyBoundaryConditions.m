function U = applyBoundaryConditions(U,UInf,J,wallSlope,gam)
% Boundary conditions:
%   left  : fixed supersonic freestream inflow;
%   top   : fixed freestream / pressure-farfield approximation;
%   right : second-order extrapolation;
%   bottom: inviscid slip wall on flat plate and wedge.

[ny,nx,~] = size(U);

% Left boundary: prescribed supersonic inflow.
U(:,1,:) = repmat(UInf,ny,1,1);

% Top boundary: freestream state, placed far enough from measured shock.
U(end,:,:) = repmat(UInf,1,nx,1);

% Right boundary: extrapolation. Use interior rows only; wall/top are handled
% separately below/above.
U(2:end-1,end,:) = 2*U(2:end-1,end-1,:)-U(2:end-1,end-2,:);

% Prevent an extrapolated outlet from becoming non-physical before the wall
% condition is imposed. Fall back locally to first-order extrapolation.
rho = U(:,:,1);
rhou = U(:,:,2);
rhov = U(:,:,3);
E = U(:,:,4);
p = (gam-1)*(E-0.5*(rhou.^2+rhov.^2)./max(rho,eps));
bad = ~isfinite(rho(:,end)) | ~isfinite(p(:,end)) | ...
      rho(:,end) <= 0 | p(:,end) <= 0;
if any(bad)
    for k = 1:4
        temp = U(:,:,k);
        temp(bad,end) = temp(bad,end-1);
        U(:,:,k) = temp;
    end
end

% Inviscid slip wall. Copy rho and p from the first interior line, project
% velocity onto the local wall tangent, and rebuild total energy.
rhoI = U(2,:,1);
rhouI = U(2,:,2);
rhovI = U(2,:,3);
EI = U(2,:,4);
uI = rhouI./rhoI;
vI = rhovI./rhoI;
pI = (gam-1)*(EI-0.5*rhoI.*(uI.^2+vI.^2));

m = wallSlope(1,:);
normalizer = sqrt(1+m.^2);
tx = 1./normalizer;
ty = m./normalizer;
Vt = uI.*tx+vI.*ty;
uW = Vt.*tx;
vW = Vt.*ty;

U(1,:,1) = rhoI;
U(1,:,2) = rhoI.*uW;
U(1,:,3) = rhoI.*vW;
U(1,:,4) = pI/(gam-1)+0.5*rhoI.*(uW.^2+vW.^2);

% Restore the top-left and top-right freestream corners.
U(end,1,:) = UInf;
U(end,end,:) = UInf;

% J is an input intentionally: it documents that BCs are imposed on physical
% conservative variables U, not on mapped JU. Suppress unused warning.
if isempty(J)
    error('Grid Jacobian must be supplied.')
end
end
