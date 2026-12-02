function [dpdx,dpdy] = gradientPhysical(X,Y,p)
% Central differences using local physical coordinates. The grid is
% body-fitted and mildly skewed; directional derivatives are converted with
% the mapping metrics.

[ny,nx] = size(p);
pxi = zeros(ny,nx);
peta = zeros(ny,nx);
xxi = zeros(ny,nx);
yxi = zeros(ny,nx);
xeta = zeros(ny,nx);
yeta = zeros(ny,nx);

pxi(:,2:end-1) = 0.5*(p(:,3:end)-p(:,1:end-2));
peta(2:end-1,:) = 0.5*(p(3:end,:)-p(1:end-2,:));
xxi(:,2:end-1) = 0.5*(X(:,3:end)-X(:,1:end-2));
yxi(:,2:end-1) = 0.5*(Y(:,3:end)-Y(:,1:end-2));
xeta(2:end-1,:) = 0.5*(X(3:end,:)-X(1:end-2,:));
yeta(2:end-1,:) = 0.5*(Y(3:end,:)-Y(1:end-2,:));

% One-sided boundary completion.
pxi(:,1) = p(:,2)-p(:,1);  pxi(:,end) = p(:,end)-p(:,end-1);
peta(1,:) = p(2,:)-p(1,:); peta(end,:) = p(end,:)-p(end-1,:);
xxi(:,1) = X(:,2)-X(:,1); xxi(:,end) = X(:,end)-X(:,end-1);
yxi(:,1) = Y(:,2)-Y(:,1); yxi(:,end) = Y(:,end)-Y(:,end-1);
xeta(1,:) = X(2,:)-X(1,:); xeta(end,:) = X(end,:)-X(end-1,:);
yeta(1,:) = Y(2,:)-Y(1,:); yeta(end,:) = Y(end,:)-Y(end-1,:);

jac = xxi.*yeta-xeta.*yxi;
dpdx = ( yeta.*pxi-yxi.*peta)./max(abs(jac),eps).*sign(jac+eps);
dpdy = (-xeta.*pxi+xxi.*peta)./max(abs(jac),eps).*sign(jac+eps);
end
