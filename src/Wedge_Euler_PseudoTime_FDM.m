function results = Wedge_Euler_PseudoTime_FDM(userSettings)
%WEDGE_EULER_PSEUDOTIME_FDM Steady inviscid supersonic flow over a wedge.
%
%   RESULTS = WEDGE_EULER_PSEUDOTIME_FDM() solves the 2-D compressible
%   Euler equations with a finite-difference MacCormack predictor-corrector
%   method. Physical time is NOT the quantity of interest: explicit
%   pseudo-time marching is used until a steady state is obtained.
%
%   The study sweeps
%       M_inf = [2.0 2.5 3.0 3.5 4.0]
%   and wedge deflection angles in 2 degree increments. Only attached weak
%   oblique shocks are retained. Numerical shock angle and downstream flow
%   properties are compared with the theta-beta-M relation and the normal-
%   shock relations applied to M_n1 = M_inf*sin(beta).
%
%   The physical domain contains a flat lower boundary followed by a wedge.
%   A body-fitted algebraic mapping converts it to a rectangular
%   computational domain, so the scheme remains finite-difference (FDM)
%   while the slip wall is represented exactly rather than as a stair-step.
%
%   Main outputs:
%     1) shock angle beta vs wedge angle theta;
%     2) downstream Mach number M2;
%     3) p2/p1, T2/T1 and rho2/rho1;
%     4) representative Mach, pressure, temperature, density, u and v contours;
%     5) continuity, x-momentum and y-momentum convergence histories;
%     6) CSV/MAT results when saveResults = true.
%
%   Example:
%       results = Wedge_Euler_PseudoTime_FDM();
%
%   Faster development run:
%       s.fastMode = true;
%       s.makePlots = true;
%       results = Wedge_Euler_PseudoTime_FDM(s);
%
%   Run one representative case only:
%       s.runSweep = false;
%       s.singleMach = 3.0;
%       s.singleThetaDeg = 20;
%       results = Wedge_Euler_PseudoTime_FDM(s);
%
% -------------------------------------------------------------------------
% Governing equations in physical Cartesian coordinates:
%
%       dU/dt + dF/dx + dG/dy = 0
%
%       U = [rho, rho*u, rho*v, rho*E]^T
%
% with p = (gamma-1)[rho*E - 0.5*rho(u^2+v^2)].
%
% Algebraic mapping:
%
%       x = xi
%       y = y_w(xi) + eta [H-y_w(xi)],       0 <= eta <= 1
%
% gives
%
%       d(JU)/dt + d(JF)/dxi + d(G-y_xi F)/deta = 0,
%
% where J = H-y_w and y_xi = (1-eta) dy_w/dxi.
%
% This conservative mapped form is marched with MacCormack FDM and a
% pressure-switch artificial dissipation term for shock stabilization.
% -------------------------------------------------------------------------

if nargin < 1
    userSettings = struct;
end
assert(isstruct(userSettings),'Input must be a settings structure.')

cfg = completeSettings(userSettings);

if cfg.fastMode
    cfg.nx = min(cfg.nx,81);
    cfg.ny = min(cfg.ny,61);
    cfg.maximumIterations = min(cfg.maximumIterations,4500);
    cfg.convergenceTolerance = max(cfg.convergenceTolerance,2e-6);
end

fprintf('\n============================================================\n')
fprintf(' Steady 2-D Euler flow over a wedge - pseudo-time FDM\n')
fprintf(' MacCormack predictor-corrector + pressure-switch damping\n')
fprintf('============================================================\n')
fprintf('Grid              : %d x %d\n',cfg.nx,cfg.ny)
fprintf('CFL               : %.3f\n',cfg.CFL)
fprintf('Artificial visc.  : Cxi = %.3f, Ceta = %.3f\n', ...
    cfg.artificialViscosityXi,cfg.artificialViscosityEta)
fprintf('Wedge increment   : %.1f deg\n',cfg.thetaStepDeg)

if cfg.runSweep
    MachList = cfg.MachList(:).';
else
    MachList = cfg.singleMach;
end

rows = struct([]);
rowCounter = 0;
representative = [];

for iM = 1:numel(MachList)
    M1 = MachList(iM);
    [thetaMaxDeg,betaAtMaxDeg] = maximumAttachedDeflection(M1,cfg.gamma);

    if cfg.runSweep
        lastTheta = floor((thetaMaxDeg-cfg.attachmentSafetyDeg)/cfg.thetaStepDeg) ...
                    *cfg.thetaStepDeg;
        thetaList = cfg.thetaStartDeg:cfg.thetaStepDeg:lastTheta;
    else
        thetaList = cfg.singleThetaDeg;
        if thetaList >= thetaMaxDeg
            error(['Requested theta = %.3f deg exceeds the attached-shock ' ...
                   'limit %.3f deg at M = %.2f.'], ...
                  thetaList,thetaMaxDeg,M1)
        end
    end

    fprintf('\nM_inf = %.2f | theta_max = %.3f deg | beta(theta_max) = %.3f deg\n', ...
        M1,thetaMaxDeg,betaAtMaxDeg)

    for itheta = 1:numel(thetaList)
        thetaDeg = thetaList(itheta);
        theory = obliqueShockTheory(M1,thetaDeg,cfg.gamma);

        fprintf('  theta = %5.1f deg : ',thetaDeg)
        sol = solveWedgeCase(M1,thetaDeg,cfg);
        measured = measureWedgeSolution(sol,M1,thetaDeg,cfg);

        rowCounter = rowCounter + 1;
        rows(rowCounter).M1 = M1;
        rows(rowCounter).thetaDeg = thetaDeg;
        rows(rowCounter).thetaMaxDeg = thetaMaxDeg;
        rows(rowCounter).converged = sol.converged;
        rows(rowCounter).stable = sol.stable;
        rows(rowCounter).iterations = sol.iterations;
        rows(rowCounter).finalResidual = sol.finalResidual;

        rows(rowCounter).betaCFD = measured.betaDeg;
        rows(rowCounter).betaTheory = theory.betaDeg;
        rows(rowCounter).betaErrorDeg = measured.betaDeg-theory.betaDeg;
        rows(rowCounter).betaErrorPercent = ...
            100*abs(measured.betaDeg-theory.betaDeg)/theory.betaDeg;

        rows(rowCounter).M2CFD = measured.M2;
        rows(rowCounter).M2Theory = theory.M2;
        rows(rowCounter).p2p1CFD = measured.p2p1;
        rows(rowCounter).p2p1Theory = theory.p2p1;
        rows(rowCounter).T2T1CFD = measured.T2T1;
        rows(rowCounter).T2T1Theory = theory.T2T1;
        rows(rowCounter).rho2rho1CFD = measured.rho2rho1;
        rows(rowCounter).rho2rho1Theory = theory.rho2rho1;

        fprintf('beta_CFD = %6.2f, beta_th = %6.2f deg, residual = %.3e\n', ...
            measured.betaDeg,theory.betaDeg,sol.finalResidual)

        if abs(M1-cfg.representativeMach) < 1e-12 && ...
                abs(thetaDeg-cfg.representativeThetaDeg) < 1e-12
            representative = sol;
            representative.measured = measured;
            representative.theory = theory;
        end
    end
end

resultsTable = struct2table(rows);
results = struct;
results.settings = cfg;
results.table = resultsTable;
results.representative = representative;

fprintf('\nSummary of numerical vs analytical weak-shock results:\n')
disp(resultsTable(:,{'M1','thetaDeg','betaCFD','betaTheory', ...
    'M2CFD','M2Theory','p2p1CFD','p2p1Theory','converged'}))

if cfg.makePlots
    figures = makeStudyPlots(resultsTable,representative,cfg);
else
    figures = gobjects(0);
end
results.figures = figures;

if cfg.saveResults
    if ~exist(cfg.outputDirectory,'dir')
        mkdir(cfg.outputDirectory)
    end
    writetable(resultsTable,fullfile(cfg.outputDirectory,'wedge_sweep_results.csv'))
    save(fullfile(cfg.outputDirectory,'wedge_euler_results.mat'),'results')
    for k = 1:numel(figures)
        if isgraphics(figures(k))
            exportgraphics(figures(k),fullfile(cfg.outputDirectory, ...
                sprintf('wedge_figure_%02d.png',k)),'Resolution',220)
        end
    end
end
end
