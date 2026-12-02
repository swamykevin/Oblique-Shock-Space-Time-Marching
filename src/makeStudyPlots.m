function figs = makeStudyPlots(T,rep,cfg)
vis = cfg.figureVisibility;
MachList = unique(T.M1).';
figs = gobjects(0);

% --- Figure 1: theta-beta-M chart, numerical vs analytical ----------------
figs(end+1) = figure('Visible',vis,'Name','Wedge angle vs shock angle');
hold on
for M = MachList
    idx = T.M1==M & isfinite(T.betaTheory);
    plot(T.thetaDeg(idx),T.betaTheory(idx),'-','LineWidth',1.8, ...
        'DisplayName',sprintf('Theory M_1 = %.1f',M))
    plot(T.thetaDeg(idx),T.betaCFD(idx),'o','MarkerSize',5, ...
        'LineWidth',1.1,'HandleVisibility','off')
end
grid on; box on
xlabel('Wedge deflection angle, \theta (deg)')
ylabel('Shock angle, \beta (deg)')
title('Weak oblique shock: wedge angle vs shock angle')
legend('Location','best')

% --- Figure 2: M2 comparison, report-like two-panel plot ------------------
figs(end+1) = figure('Visible',vis,'Name','Downstream Mach comparison');
subplot(1,2,1); hold on
for M = MachList
    idx = T.M1==M;
    plot(T.thetaDeg(idx),T.M2Theory(idx),'-','LineWidth',1.8, ...
        'DisplayName',sprintf('Theory M_1=%.1f',M))
    plot(T.thetaDeg(idx),T.M2CFD(idx),'o','MarkerSize',4, ...
        'HandleVisibility','off')
end
grid on; box on
xlabel('\theta (deg)'); ylabel('Downstream Mach number, M_2')
title('M_2 vs wedge angle')
legend('Location','best')
subplot(1,2,2)
plotFixedThetaComparison(T,'M2CFD','M2Theory','Downstream Mach number, M_2')
title('M_2 vs upstream Mach number')

% --- Figures 3-5: shock-strength ratios ----------------------------------
figs(end+1) = ratioFigure(T,'p2p1CFD','p2p1Theory','Pressure ratio, p_2/p_1', ...
    'Pressure ratio across weak oblique shock',vis);
figs(end+1) = ratioFigure(T,'T2T1CFD','T2T1Theory','Temperature ratio, T_2/T_1', ...
    'Temperature ratio across weak oblique shock',vis);
figs(end+1) = ratioFigure(T,'rho2rho1CFD','rho2rho1Theory','Density ratio, \rho_2/\rho_1', ...
    'Density ratio across weak oblique shock',vis);

% --- Representative contour fields ---------------------------------------
if ~isempty(rep)
    figs(end+1) = figure('Visible',vis,'Name','Representative wedge contours');
    tiledlayout(2,3,'TileSpacing','compact','Padding','compact')

    nexttile
    contourf(rep.X,rep.Y,rep.Mach,60,'LineColor','none'); colorbar
    hold on; plot(rep.X(1,:),rep.Y(1,:),'k-','LineWidth',1.5)
    if isfield(rep,'measured') && ~isempty(rep.measured.shockFitX)
        plot(rep.measured.shockFitX,rep.measured.shockFitY,'w.','MarkerSize',7)
    end
    axis equal tight; xlabel('x/L'); ylabel('y/L')
    titleText = ['Mach, M_{\infty}=',num2str(rep.Minf,'%.1f'), ...
        ', \theta=',num2str(rep.thetaDeg,'%.0f'),'^{\circ}'];
    title(titleText,'Interpreter','tex')

    nexttile
    contourf(rep.X,rep.Y,rep.p/(1/cfg.gamma),60,'LineColor','none'); colorbar
    hold on; plot(rep.X(1,:),rep.Y(1,:),'k-','LineWidth',1.5)
    axis equal tight; xlabel('x/L'); ylabel('y/L'); title('p/p_\infty')

    nexttile
    contourf(rep.X,rep.Y,rep.T,60,'LineColor','none'); colorbar
    hold on; plot(rep.X(1,:),rep.Y(1,:),'k-','LineWidth',1.5)
    axis equal tight; xlabel('x/L'); ylabel('y/L'); title('T/T_\infty')

    nexttile
    contourf(rep.X,rep.Y,rep.rho,60,'LineColor','none'); colorbar
    hold on; plot(rep.X(1,:),rep.Y(1,:),'k-','LineWidth',1.5)
    axis equal tight; xlabel('x/L'); ylabel('y/L'); title('\rho/\rho_\infty')

    nexttile
    contourf(rep.X,rep.Y,rep.u,60,'LineColor','none'); colorbar
    hold on; plot(rep.X(1,:),rep.Y(1,:),'k-','LineWidth',1.5)
    axis equal tight; xlabel('x/L'); ylabel('y/L'); title('u/a_\infty')

    nexttile
    contourf(rep.X,rep.Y,rep.v,60,'LineColor','none'); colorbar
    hold on; plot(rep.X(1,:),rep.Y(1,:),'k-','LineWidth',1.5)
    axis equal tight; xlabel('x/L'); ylabel('y/L'); title('v/a_\infty')

    % Use the requested MATLAB jet colour map for every contour axis.
    colormap(jet)

    % Separate convergence figure: continuity and momentum equations only.
    figs(end+1) = figure('Visible',vis,'Name','Representative convergence');
    semilogy(max(rep.continuityResidualHistory,realmin),'LineWidth',1.6)
    hold on
    semilogy(max(rep.xMomentumResidualHistory,realmin),'LineWidth',1.6)
    semilogy(max(rep.yMomentumResidualHistory,realmin),'LineWidth',1.6)
    grid on; box on
    xlabel('Pseudo-time iteration')
    ylabel('Normalized update residual')
    titleText = ['Convergence, M_{\infty}=',num2str(rep.Minf,'%.1f'), ...
        ', \theta=',num2str(rep.thetaDeg,'%.0f'),'^{\circ}'];
    title(titleText,'Interpreter','tex')
    legend('Continuity','X-Momentum','Y-Momentum','Location','best')
end
end
