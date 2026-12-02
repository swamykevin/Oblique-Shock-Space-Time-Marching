function sol = solveWedgeCase(Minf,thetaDeg,cfg)
% Solve one steady wedge-flow case by explicit pseudo-time marching.

gam = cfg.gamma;
theta = deg2rad(thetaDeg);

% Freestream nondimensionalization: rho_inf = 1, a_inf = 1.
rhoInf = 1.0;
pInf = 1/gam;
uInf = Minf;
vInf = 0;
EInf = pInf/(gam-1) + 0.5*rhoInf*(uInf^2+vInf^2);
UInf = reshape([rhoInf,rhoInf*uInf,rhoInf*vInf,EInf],1,1,4);

% Body-fitted algebraic grid.
[xi,eta,X,Y,J,yXi,wallY,wallSlope,dxi,deta] = ...
    makeMappedGrid(theta,cfg);
J3 = repmat(J,1,1,4);
yXi3 = repmat(yXi,1,1,4);

% Uniform freestream initial guess. It deliberately violates the wedge-wall
% condition downstream of the corner, so compression waves develop and the
% solution relaxes to the steady oblique-shock state.
U = repmat(UInf,cfg.ny,cfg.nx,1);
U = applyBoundaryConditions(U,UInf,J,wallSlope,gam);
Q = U.*J3;

residualHistory = nan(cfg.maximumIterations,1);
continuityResidualHistory = nan(cfg.maximumIterations,1);
xMomentumResidualHistory = nan(cfg.maximumIterations,1);
yMomentumResidualHistory = nan(cfg.maximumIterations,1);
energyResidualHistory = nan(cfg.maximumIterations,1);
dtHistory = nan(cfg.maximumIterations,1);
converged = false;
stable = true;
failureMessage = '';
pseudoTime = 0;

for iteration = 1:cfg.maximumIterations
    U = Q./J3;
    [rho,u,v,p,a,F,G,isPhysical] = primitiveAndFlux(U,gam);
    if ~isPhysical
        stable = false;
        failureMessage = 'Non-physical state before predictor.';
        break
    end

    % Stable global pseudo-time step in mapped coordinates.
    metricEta = sqrt(1+yXi.^2);
    lambdaXi = abs(u)+a;
    lambdaEta = (abs(v-yXi.*u)+a.*metricEta)./J;
    spectral = lambdaXi/dxi + lambdaEta/deta;
    dt = cfg.CFL/max(spectral(:));

    Fhat = J3.*F;
    Ghat = G-yXi3.*F;
    Dold = artificialDissipation(Q,p,cfg);

    % --------------------------- Predictor -------------------------------
    Qp = Q;
    Qp(2:end-1,2:end-1,:) = Q(2:end-1,2:end-1,:) ...
        -dt/dxi*(Fhat(2:end-1,3:end,:)-Fhat(2:end-1,2:end-1,:)) ...
        -dt/deta*(Ghat(3:end,2:end-1,:)-Ghat(2:end-1,2:end-1,:)) ...
        +Dold(2:end-1,2:end-1,:);

    Up = Qp./J3;
    Up = applyBoundaryConditions(Up,UInf,J,wallSlope,gam);
    Qp = Up.*J3;

    [~,~,~,pp,~,Fp,Gp,isPhysicalPred] = primitiveAndFlux(Up,gam);
    if ~isPhysicalPred
        stable = false;
        failureMessage = 'Predictor generated a non-physical state.';
        break
    end

    FhatP = J3.*Fp;
    GhatP = Gp-yXi3.*Fp;
    Dpred = artificialDissipation(Qp,pp,cfg);

    % --------------------------- Corrector -------------------------------
    Qnew = Q;
    Qnew(2:end-1,2:end-1,:) = 0.5*( ...
        Q(2:end-1,2:end-1,:) + Qp(2:end-1,2:end-1,:) ...
        -dt/dxi*(FhatP(2:end-1,2:end-1,:)-FhatP(2:end-1,1:end-2,:)) ...
        -dt/deta*(GhatP(2:end-1,2:end-1,:)-GhatP(1:end-2,2:end-1,:)) ...
        +Dpred(2:end-1,2:end-1,:));

    Unew = Qnew./J3;
    Unew = applyBoundaryConditions(Unew,UInf,J,wallSlope,gam);
    Qnew = Unew.*J3;

    [rhoNew,uNew,vNew,pNew,aNew,~,~,isPhysicalNew] = ...
        primitiveAndFlux(Unew,gam);
    if ~isPhysicalNew
        stable = false;
        failureMessage = 'Corrector generated a non-physical state.';
        break
    end

    % Equation-wise normalized conservative-state updates. These are used
    % as steady pseudo-time convergence indicators. The overall residual
    % also includes energy, while the report plots continuity and the two
    % momentum equations requested for the wedge study.
    interiorNew = Qnew(2:end-1,2:end-1,:);
    interiorOld = Q(2:end-1,2:end-1,:);
    deltaQ = interiorNew-interiorOld;
    meanJ = mean(J(2:end-1,2:end-1),'all');
    referenceScale = meanJ*[rhoInf, rhoInf*max(abs(uInf),1), ...
        rhoInf*max(abs(uInf),1), max(EInf,1)];

    componentResidual = zeros(1,4);
    for k = 1:4
        componentResidual(k) = sqrt(mean(deltaQ(:,:,k).^2,'all')) ...
            /max(referenceScale(k),eps);
    end

    continuityResidual = componentResidual(1);
    xMomentumResidual = componentResidual(2);
    yMomentumResidual = componentResidual(3);
    energyResidual = componentResidual(4);
    residual = max(componentResidual);

    residualHistory(iteration) = residual;
    continuityResidualHistory(iteration) = continuityResidual;
    xMomentumResidualHistory(iteration) = xMomentumResidual;
    yMomentumResidualHistory(iteration) = yMomentumResidual;
    energyResidualHistory(iteration) = energyResidual;
    dtHistory(iteration) = dt;
    pseudoTime = pseudoTime+dt;
    Q = Qnew;

    if mod(iteration,cfg.displayEvery)==0
        fprintf(['  [TIME ] iter %5d | Cont = %.3e | X-Mom = %.3e | ', ...
            'Y-Mom = %.3e | Energy = %.3e | Rmax = %.3e | dt = %.3e\n'], ...
            iteration,continuityResidual,xMomentumResidual, ...
            yMomentumResidual,energyResidual,residual,dt)
    end

    if iteration >= cfg.minimumIterations
        i0 = max(1,iteration-cfg.residualSmoothingWindow+1);
        recent = residualHistory(i0:iteration);
        recent = recent(isfinite(recent));
        if ~isempty(recent) && max(recent) < cfg.convergenceTolerance
            converged = true;
            break
        end
    end
end

if stable && ~converged && iteration >= cfg.maximumIterations
    failureMessage = sprintf('Maximum iterations (%d) reached.',cfg.maximumIterations);
end

historyLength = max(1,min(iteration,cfg.maximumIterations));
residualHistory = residualHistory(1:historyLength);
continuityResidualHistory = continuityResidualHistory(1:historyLength);
xMomentumResidualHistory = xMomentumResidualHistory(1:historyLength);
yMomentumResidualHistory = yMomentumResidualHistory(1:historyLength);
energyResidualHistory = energyResidualHistory(1:historyLength);
dtHistory = dtHistory(1:historyLength);

U = Q./J3;
[rho,u,v,p,a,~,~,~] = primitiveAndFlux(U,gam);
Mach = sqrt(u.^2+v.^2)./a;
T = gam*p./rho;  % with a_inf^2 = gamma p_inf/rho_inf = 1

sol.Minf = Minf;
sol.thetaDeg = thetaDeg;
sol.gamma = gam;
sol.xi = xi;
sol.eta = eta;
sol.X = X;
sol.Y = Y;
sol.J = J;
sol.wallY = wallY;
sol.wallSlope = wallSlope;
sol.rho = rho;
sol.u = u;
sol.v = v;
sol.p = p;
sol.T = T;
sol.Mach = Mach;
sol.residualHistory = residualHistory;
sol.continuityResidualHistory = continuityResidualHistory;
sol.xMomentumResidualHistory = xMomentumResidualHistory;
sol.yMomentumResidualHistory = yMomentumResidualHistory;
sol.energyResidualHistory = energyResidualHistory;
sol.dtHistory = dtHistory;
sol.iterations = historyLength;
sol.finalResidual = residualHistory(find(isfinite(residualHistory),1,'last'));
sol.pseudoTime = pseudoTime;
sol.converged = converged;
sol.stable = stable;
sol.failureMessage = failureMessage;
end
