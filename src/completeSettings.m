function cfg = completeSettings(cfg)
% Numerical study settings.
cfg = setDefault(cfg,'gamma',1.4);
cfg = setDefault(cfg,'MachList',[2.0 2.5 3.0 3.5 4.0]);
cfg = setDefault(cfg,'thetaStartDeg',2);
cfg = setDefault(cfg,'thetaStepDeg',2);          % assignment/report-like sweep
cfg = setDefault(cfg,'attachmentSafetyDeg',1.0); % avoid near-detachment singularity

% Computational domain. x is nondimensionalized by a reference length.
cfg = setDefault(cfg,'Lx',1.0);
cfg = setDefault(cfg,'H',1.0);
cfg = setDefault(cfg,'xVertex',0.20);            % flat plate before compression corner
cfg = setDefault(cfg,'nx',121);
cfg = setDefault(cfg,'ny',91);

% Explicit pseudo-time integration.
cfg = setDefault(cfg,'CFL',0.38);
cfg = setDefault(cfg,'maximumIterations',9000);
cfg = setDefault(cfg,'minimumIterations',500);
cfg = setDefault(cfg,'convergenceTolerance',5e-7);
cfg = setDefault(cfg,'displayEvery',500);
cfg = setDefault(cfg,'artificialViscosityXi',0.10);
cfg = setDefault(cfg,'artificialViscosityEta',0.10);
cfg = setDefault(cfg,'residualSmoothingWindow',20);

% Study controls.
cfg = setDefault(cfg,'runSweep',true);
cfg = setDefault(cfg,'singleMach',3.0);
cfg = setDefault(cfg,'singleThetaDeg',20.0);
cfg = setDefault(cfg,'representativeMach',3.0);
cfg = setDefault(cfg,'representativeThetaDeg',20.0);
cfg = setDefault(cfg,'makePlots',true);
cfg = setDefault(cfg,'saveResults',false);
cfg = setDefault(cfg,'outputDirectory',fullfile(pwd,'wedge_results'));
cfg = setDefault(cfg,'fastMode',false);
cfg = setDefault(cfg,'figureVisibility','on');

% Shock measurement controls.
cfg = setDefault(cfg,'shockFitXStart',0.08); % measured from wedge vertex, /Lx
cfg = setDefault(cfg,'shockFitXEnd',0.52);   % measured from wedge vertex, /Lx
cfg = setDefault(cfg,'shockGradientPercentile',72);
cfg = setDefault(cfg,'shockBufferCells',2);

assert(cfg.gamma > 1,'gamma must be > 1.')
assert(cfg.nx >= 41 && cfg.ny >= 31,'Use at least a 41 x 31 grid.')
assert(cfg.CFL > 0 && cfg.CFL < 1,'For this explicit solver use 0 < CFL < 1.')
assert(cfg.thetaStepDeg > 0,'thetaStepDeg must be positive.')
assert(cfg.xVertex > 0 && cfg.xVertex < cfg.Lx,'xVertex must lie inside domain.')
end
