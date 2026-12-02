function fig = plotSixContours(sol,cfg,figureName,limits)
%PLOTSIXCONTOURS Required 2-by-3 normalized flow-field layout.

if nargin < 4
    limits = sharedContourLimits(sol,sol);
end
fs = sol.freestream;
fields = {sol.Mach, sol.u/fs.V, sol.v/fs.V, ...
    sol.p/fs.p, sol.T/fs.T, sol.rho/fs.rho};
labels = {'Mach','u/U_\infty','v/U_\infty', ...
    'p/p_\infty','T/T_\infty','\rho/\rho_\infty'};

fig = figure('Visible',cfg.figureVisibility,'Color','w','Name',figureName);
tl = tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
titleText = [figureName, ': M_\infty=', num2str(sol.Minf,'%.2f'), ...
    ', \theta=', num2str(sol.thetaDeg,'%.1f'), '^\circ'];
title(tl,titleText,'Interpreter','tex')
for k = 1:6
    nexttile
    levels = linspace(limits.values(k,1),limits.values(k,2),51);
    contourf(sol.X,sol.Y,fields{k},levels,'LineColor','none')
    hold on
    plot(sol.X(1,:),sol.Y(1,:),'k-','LineWidth',1.5)
    xlim(limits.x)
    ylim(limits.y)
    caxis(limits.values(k,:))
    box on
    colorbar
    xlabel('x/L')
    ylabel('y/L')
    title(labels{k})
end
colormap(fig,jet)
end
