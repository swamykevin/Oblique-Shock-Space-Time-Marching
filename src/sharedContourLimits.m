function limits = sharedContourLimits(spaceSol,timeSol)
%SHAREDCONTOURLIMITS Common field and axis limits for both methods.

spaceFields = normalizedFields(spaceSol);
timeFields = normalizedFields(timeSol);
limits.values = zeros(6,2);

for k = 1:6
    values = [spaceFields{k}(:);timeFields{k}(:)];
    values = values(isfinite(values));
    if isempty(values)
        error('sharedContourLimits:NoFiniteData', ...
            'Contour field %d contains no finite values.',k)
    end
    lower = min(values);
    upper = max(values);
    span = upper-lower;
    if span <= 10*eps(max(abs([lower upper])))
        padding = max(1e-9,1e-6*max(abs([lower upper 1])));
    else
        padding = 0.01*span;
    end
    limits.values(k,:) = [lower-padding,upper+padding];
end

limits.x = [min([spaceSol.X(:);timeSol.X(:)]), ...
            max([spaceSol.X(:);timeSol.X(:)])];
limits.y = [min([spaceSol.Y(:);timeSol.Y(:)]), ...
            max([spaceSol.Y(:);timeSol.Y(:)])];
end

function fields = normalizedFields(sol)
fs = sol.freestream;
fields = {sol.Mach,sol.u/fs.V,sol.v/fs.V, ...
    sol.p/fs.p,sol.T/fs.T,sol.rho/fs.rho};
end
