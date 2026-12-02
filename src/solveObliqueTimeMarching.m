function sol = solveObliqueTimeMarching(Minf,thetaDeg,cfg)
%SOLVEOBLIQUETIMEMARCHING Pseudo-time solution of steady wedge flow.
%
% This named wrapper keeps the public API parallel to
% solveObliqueSpaceMarching while retaining the validated mapped-grid
% MacCormack implementation in solveWedgeCase.

sol = solveWedgeCase(Minf,thetaDeg,cfg);
sol.method = 'Pseudo-time marching';
sol.freestream.rho = 1.0;
sol.freestream.p = 1/cfg.gamma;
sol.freestream.T = 1.0;
sol.freestream.u = Minf;
sol.freestream.v = 0.0;
sol.freestream.V = Minf;
sol.diagnostics.coordinate = (1:sol.iterations).';
sol.diagnostics.coordinateName = 'Pseudo-time iteration';
sol.diagnostics.normalizedChange = [ ...
    sol.continuityResidualHistory(:).'; ...
    sol.xMomentumResidualHistory(:).'; ...
    sol.yMomentumResidualHistory(:).'; ...
    sol.energyResidualHistory(:).'];
end
