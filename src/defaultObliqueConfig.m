function cfg = defaultObliqueConfig(userSettings)
%DEFAULTOBLIQUECONFIG Settings shared by both wedge-flow solvers.

if nargin < 1
    userSettings = struct;
end

cfg = completeSettings(userSettings);

% The legacy time-solver defaults did not save output. The comparison
% repository does, unless the caller explicitly opts out.
if ~isfield(userSettings,'saveResults')
    cfg.saveResults = true;
end
if ~isfield(userSettings,'outputDirectory')
    cfg.outputDirectory = '';
end
if ~isfield(userSettings,'MachList')
    cfg.MachList = [2.0 2.5 3.0 3.5 4.0];
end
if ~isfield(userSettings,'nx')
    cfg.nx = 81;
end
if ~isfield(userSettings,'ny')
    cfg.ny = 61;
end
if ~isfield(userSettings,'maximumIterations')
    cfg.maximumIterations = 4500;
end
if ~isfield(userSettings,'convergenceTolerance')
    cfg.convergenceTolerance = 2e-6;
end
if ~isfield(userSettings,'displayEvery')
    cfg.displayEvery = 250;
end
if ~isfield(userSettings,'representativeMach')
    cfg.representativeMach = 3.0;
end
if ~isfield(userSettings,'representativeThetaDeg')
    cfg.representativeThetaDeg = 12.0;
end

% Numerical parameter sweep. Cases above the attached-shock limit are
% skipped automatically.
cfg = setDefault(cfg,'wedgeAngleListDeg',[4 8 12 16 20]);
cfg = setDefault(cfg,'runSpaceSweep',true);
cfg = setDefault(cfg,'runTimeSweep',true);

% Space-marching settings. The y grid reuses cfg.ny so both methods have
% comparable transverse resolution.
cfg = setDefault(cfg,'spaceCFL',0.20);
cfg = setDefault(cfg,'spaceArtificialViscosity',0.65);
cfg = setDefault(cfg,'spaceMaximumSteps',100000);
cfg = setDefault(cfg,'spaceMinimumStreamwiseMach',1.001);
cfg = setDefault(cfg,'spaceDisplayEvery',250);
if ~isfield(userSettings,'spaceDisplayEvery')
    cfg.spaceDisplayEvery = cfg.displayEvery;
end

% Output controls used by the comparison driver.
cfg = setDefault(cfg,'figureVisibility','on');

assert(all(cfg.MachList > 1),'All upstream Mach numbers must exceed one.')
assert(all(cfg.wedgeAngleListDeg > 0), ...
    'All wedge angles must be positive.')
assert(cfg.spaceCFL > 0 && cfg.spaceCFL <= 1, ...
    'Use 0 < spaceCFL <= 1.')
end
