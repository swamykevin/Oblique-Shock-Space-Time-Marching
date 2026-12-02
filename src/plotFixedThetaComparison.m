function plotFixedThetaComparison(T,cfdName,theoryName,yLabelText)
hold on
fixedTheta = [4 8 12 16 20];
for theta = fixedTheta
    idx = abs(T.thetaDeg-theta)<1e-10;
    if nnz(idx)>=2
        [M,ord] = sort(T.M1(idx));
        cfd = T.(cfdName)(idx); cfd = cfd(ord);
        theory = T.(theoryName)(idx); theory = theory(ord);
        plot(M,theory,'-','LineWidth',1.7, ...
            'DisplayName',['Theory \theta=',num2str(theta,'%g'),'^{\circ}'])
        plot(M,cfd,'o','MarkerSize',4,'HandleVisibility','off')
    end
end
grid on; box on
xlabel('Upstream Mach number, M_1')
ylabel(yLabelText)
legend('Location','best')
end
