function figs = plotObliqueComparisons(T,spaceSol,timeSol,cfg)
%PLOTOBLIQUECOMPARISONS Trend, contour, and residual figures.

figs = gobjects(0);

figs(end+1) = figure('Visible',cfg.figureVisibility,'Color','w', ...
    'Name','Wedge angle versus shock angle');
hold on
for M = unique(T.M1).'
    idx = T.M1==M;
    plot(T.thetaDeg(idx),T.betaTheory(idx),'-','LineWidth',1.8, ...
        'DisplayName',['Theory, M_\infty=',num2str(M,'%.1f')])
    plot(T.thetaDeg(idx),T.betaSpace(idx),'o--','LineWidth',1.1, ...
        'DisplayName',['Space, M_\infty=',num2str(M,'%.1f')])
    plot(T.thetaDeg(idx),T.betaTime(idx),'s:','LineWidth',1.2, ...
        'DisplayName',['Pseudo-time, M_\infty=',num2str(M,'%.1f')])
end
grid on; box on
xlabel('Wedge angle, \theta (deg)')
ylabel('Shock angle, \beta (deg)')
title('Wedge angle versus attached weak-shock angle')
legend('Location','eastoutside')

figs(end+1) = trendFigure(T,'thetaDeg', ...
    {'M2','p2p1','T2T1','rho2rho1'}, ...
    {'M_2','p_2/p_1','T_2/T_1','\rho_2/\rho_1'}, ...
    'Wedge angle, \theta (deg)','Downstream state versus wedge angle',cfg);

figs(end+1) = trendFigure(T,'M1', ...
    {'M2','p2p1','T2T1','rho2rho1'}, ...
    {'M_2','p_2/p_1','T_2/T_1','\rho_2/\rho_1'}, ...
    'Upstream Mach number, M_\infty','Downstream state versus upstream Mach',cfg);

contourLimits = sharedContourLimits(spaceSol,timeSol);
figs(end+1) = plotSixContours( ...
    spaceSol,cfg,'Space marching contours',contourLimits);
figs(end+1) = plotSixContours( ...
    timeSol,cfg,'Pseudo-time marching contours',contourLimits);

figs(end+1) = figure('Visible',cfg.figureVisibility,'Color','w', ...
    'Name','Residual histories');
tiledlayout(1,2,'TileSpacing','compact','Padding','compact')
nexttile
plotResidualPanel(spaceSol)
nexttile
plotResidualPanel(timeSol)
end

function fig = trendFigure(T,xName,prefixes,yLabels,xLabelText,mainTitle,cfg)
fig = figure('Visible',cfg.figureVisibility,'Color','w','Name',mainTitle);
tl = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
title(tl,mainTitle)

if strcmp(xName,'thetaDeg')
    grouping = unique(T.M1).';
    groupName = 'M_\infty';
    groupField = 'M1';
else
    grouping = unique(T.thetaDeg).';
    groupName = '\theta';
    groupField = 'thetaDeg';
end

for q = 1:4
    nexttile; hold on
    colors = lines(numel(grouping));
    for ig = 1:numel(grouping)
        group = grouping(ig);
        idx = T.(groupField)==group;
        xAll = T.(xName);
        [x,order] = sort(xAll(idx));
        theoryAll = T.([prefixes{q},'Theory']);
        spaceAll = T.([prefixes{q},'Space']);
        timeAll = T.([prefixes{q},'Time']);
        theory = theoryAll(idx);
        space = spaceAll(idx);
        time = timeAll(idx);
        theory = theory(order); space = space(order); time = time(order);
        plot(x,theory,'-','Color',colors(ig,:),'LineWidth',1.5, ...
            'DisplayName',['Theory, ',groupName,'=',num2str(group,'%.1f')])
        plot(x,space,'o--','Color',colors(ig,:),'LineWidth',1.0, ...
            'DisplayName',['Space, ',groupName,'=',num2str(group,'%.1f')])
        plot(x,time,'s:','Color',colors(ig,:),'LineWidth',1.1, ...
            'DisplayName',['Pseudo-time, ',groupName,'=',num2str(group,'%.1f')])
    end
    grid on; box on
    xlabel(xLabelText); ylabel(yLabels{q})
    if q==1
        legend('Location','eastoutside')
    end
end
end

function plotResidualPanel(sol)
R = max(sol.diagnostics.normalizedChange,realmin);
if strcmp(sol.method,'Space marching')
    coordinate = sol.diagnostics.coordinate;
    coordinate = coordinate/max(sol.X(:));
    xlabelText = 'x/L';
else
    coordinate = sol.diagnostics.coordinate;
    xlabelText = 'Pseudo-time iteration';
end
semilogy(coordinate,R.','LineWidth',1.2)
grid on; box on
xlabel(xlabelText)
ylabel('Normalized conservative update')
title([sol.method,' residuals'])
legend('Continuity','x-momentum','y-momentum','Energy','Location','best')
end
