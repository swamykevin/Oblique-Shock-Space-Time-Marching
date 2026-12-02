function measured = measureWedgeSolution(sol,M1,thetaDeg,cfg)
% Locate the captured shock from |grad p|, fit a straight shock line, and
% average states on either side of the fitted line.

X = sol.X;
Y = sol.Y;
p = sol.p;
rho = sol.rho;
T = sol.T;
Mach = sol.Mach;
wallY = sol.wallY;

% Physical pressure-gradient estimate on the nonuniform mapped grid.
[dpdx,dpdy] = gradientPhysical(X,Y,p);
gradp = hypot(dpdx,dpdy);

xRel = X-cfg.xVertex;
fitMask = xRel >= cfg.shockFitXStart*cfg.Lx & ...
          xRel <= cfg.shockFitXEnd*cfg.Lx;
fitMask(1:cfg.shockBufferCells,:) = false;
fitMask(end-cfg.shockBufferCells+1:end,:) = false;

candidateValues = gradp(fitMask & isfinite(gradp));
if isempty(candidateValues)
    measured = nanMeasurement;
    return
end
threshold = percentileLocal(candidateValues,cfg.shockGradientPercentile);
shockMask = fitMask & gradp >= threshold;

% Extract one strongest pressure-gradient point per x-column. This suppresses
% the broad artificial-viscosity shock thickness before line fitting.
xPts = [];
yPts = [];
for i = 2:size(X,2)-1
    col = shockMask(:,i);
    if any(col)
        jj = find(col);
        [~,loc] = max(gradp(jj,i));
        j = jj(loc);
        % Reject a wall-adjacent pressure gradient.
        localSpacing = max(abs(Y(min(j+1,end),i)-Y(max(j-1,1),i))/2,eps);
        if Y(j,i)-wallY(j,i) > cfg.shockBufferCells*localSpacing
            xPts(end+1,1) = X(j,i); %#ok<AGROW>
            yPts(end+1,1) = Y(j,i); %#ok<AGROW>
        end
    end
end

if numel(xPts) < 8
    measured = nanMeasurement;
    return
end

% Iteratively fit y = a(x-x_vertex)+b and reject outliers.
xr = xPts-cfg.xVertex;
keep = true(size(xr));
for pass = 1:3
    coeff = polyfit(xr(keep),yPts(keep),1);
    residual = yPts-(coeff(1)*xr+coeff(2));
    sigma = 1.4826*median(abs(residual(keep)-median(residual(keep)))+eps);
    keep = abs(residual) < max(2.5*sigma,0.005*cfg.H);
    if nnz(keep) < 8
        keep(:) = true;
        break
    end
end
coeff = polyfit(xr(keep),yPts(keep),1);
betaDeg = rad2deg(atan(coeff(1)));
shockY = coeff(1)*(X-cfg.xVertex)+coeff(2);

% Average upstream and downstream states away from shock and boundaries.
% Only use the early straight portion before interaction with the top BC.
stateMaskX = xRel > 0.20*cfg.Lx & xRel < 0.52*cfg.Lx;
localCellHeight = sol.J/(cfg.ny-1);
buffer = 1.5*localCellHeight;
above = stateMaskX & Y > shockY+buffer & Y < cfg.H-2*localCellHeight;
below = stateMaskX & Y < shockY-buffer & Y > wallY+1.5*localCellHeight;

% Upstream region should remain essentially freestream; use measured averages
% so numerical diffusion/error is included in the reported CFD ratios.
if nnz(above) < 20 || nnz(below) < 20
    measured = nanMeasurement;
    measured.betaDeg = betaDeg;
    return
end

p1 = mean(p(above),'omitnan');
p2 = mean(p(below),'omitnan');
rho1 = mean(rho(above),'omitnan');
rho2 = mean(rho(below),'omitnan');
T1 = mean(T(above),'omitnan');
T2 = mean(T(below),'omitnan');
M2 = mean(Mach(below),'omitnan');

measured.betaDeg = betaDeg;
measured.M2 = M2;
measured.p2p1 = p2/p1;
measured.T2T1 = T2/T1;
measured.rho2rho1 = rho2/rho1;
measured.shockFitX = xPts(keep);
measured.shockFitY = yPts(keep);
measured.shockLineY = shockY;
measured.upstreamMask = above;
measured.downstreamMask = below;
measured.M1Measured = mean(Mach(above),'omitnan');
measured.thetaDeg = thetaDeg;
measured.M1Target = M1;
end
