function [xi,eta,X,Y,J,yXi,wallY,wallSlope,dxi,deta] = ...
    makeMappedGrid(theta,cfg)
% Rectangular computational grid mapped to flat-plate + wedge physical grid.

xi = linspace(0,cfg.Lx,cfg.nx);
eta = linspace(0,1,cfg.ny).';
dxi = xi(2)-xi(1);
deta = eta(2)-eta(1);

m = tan(theta);
wallY1D = zeros(1,cfg.nx);
wallSlope1D = zeros(1,cfg.nx);
mask = xi > cfg.xVertex;
wallY1D(mask) = m*(xi(mask)-cfg.xVertex);
wallSlope1D(mask) = m;

if any(cfg.H-wallY1D <= 0.12*cfg.H)
    error('Wedge is too tall for the selected H. Increase cfg.H.')
end

[X,ETA] = meshgrid(xi,eta);
wallY = repmat(wallY1D,cfg.ny,1);
wallSlope = repmat(wallSlope1D,cfg.ny,1);
J = repmat(cfg.H-wallY1D,cfg.ny,1);
Y = wallY + ETA.*J;
yXi = (1-ETA).*wallSlope;
end
