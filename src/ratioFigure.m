function fig = ratioFigure(T,cfdName,theoryName,yLabelText,figTitle,vis)
fig = figure('Visible',vis,'Name',figTitle);
subplot(1,2,1); hold on
MachList = unique(T.M1).';
for M = MachList
    idx = T.M1==M;
    plot(T.thetaDeg(idx),T.(theoryName)(idx),'-','LineWidth',1.8, ...
        'DisplayName',sprintf('Theory M_1=%.1f',M))
    plot(T.thetaDeg(idx),T.(cfdName)(idx),'o','MarkerSize',4, ...
        'HandleVisibility','off')
end
grid on; box on
xlabel('Wedge deflection angle, \theta (deg)')
ylabel(yLabelText)
title([yLabelText ' vs wedge angle'])
legend('Location','best')

subplot(1,2,2)
plotFixedThetaComparison(T,cfdName,theoryName,yLabelText)
title([yLabelText ' vs M_1'])
end
