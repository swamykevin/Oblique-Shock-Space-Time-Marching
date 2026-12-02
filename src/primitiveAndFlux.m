function [rho,u,v,p,a,F,G,isPhysical] = primitiveAndFlux(U,gam)
rho = U(:,:,1);
rhou = U(:,:,2);
rhov = U(:,:,3);
E = U(:,:,4);

u = rhou./rho;
v = rhov./rho;
p = (gam-1)*(E-0.5*rho.*(u.^2+v.^2));
a = sqrt(gam*p./rho);

isPhysical = all(isfinite(rho),'all') && all(isfinite(p),'all') && ...
             all(rho > 0,'all') && all(p > 0,'all');

F = zeros(size(U));
G = zeros(size(U));
F(:,:,1) = rhou;
F(:,:,2) = rhou.*u+p;
F(:,:,3) = rhou.*v;
F(:,:,4) = (E+p).*u;
G(:,:,1) = rhov;
G(:,:,2) = rhov.*u;
G(:,:,3) = rhov.*v+p;
G(:,:,4) = (E+p).*v;
end
