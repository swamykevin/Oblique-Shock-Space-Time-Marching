function study = run_oblique_shock_comparison(userSettings)
%RUN_OBLIQUE_SHOCK_COMPARISON Compare x- and pseudo-time-marching methods.
%
%   STUDY = RUN_OBLIQUE_SHOCK_COMPARISON() runs the configured attached
%   wedge-flow sweep, creates the requested trend/contour/residual plots,
%   and saves CSV/MAT/PNG outputs under results/.

if nargin < 1
    userSettings = struct;
end
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root,'src'))
cfg = defaultObliqueConfig(userSettings);
if isempty(cfg.outputDirectory)
    cfg.outputDirectory = fullfile(root,'results');
end
if cfg.fastMode
    cfg.nx = min(cfg.nx,61);
    cfg.ny = min(cfg.ny,41);
    cfg.maximumIterations = min(cfg.maximumIterations,1500);
    cfg.minimumIterations = min(cfg.minimumIterations,150);
    cfg.convergenceTolerance = max(cfg.convergenceTolerance,1e-5);
end

fprintf('\nOblique-shock comparison: space marching vs pseudo-time marching\n')
fprintf('Grid for time solver: %d x %d; transverse space grid: %d\n', ...
    cfg.nx,cfg.ny,cfg.ny)
fprintf('Mach numbers       :'); fprintf(' %.1f',cfg.MachList); fprintf('\n')
fprintf('Angles (deg)       :'); fprintf(' %.1f',cfg.wedgeAngleListDeg); fprintf('\n')
fprintf('Progress interval  : every %d steps/iterations\n',cfg.displayEvery)

T = runObliqueSweep(cfg);

Mrep = cfg.representativeMach;
thetaRep = cfg.representativeThetaDeg;
spaceRepresentative = solveObliqueSpaceMarching(Mrep,thetaRep,cfg);
timeRepresentative = solveObliqueTimeMarching(Mrep,thetaRep,cfg);
spaceRepresentative.measured = measureWedgeSolution( ...
    spaceRepresentative,Mrep,thetaRep,cfg);
timeRepresentative.measured = measureWedgeSolution( ...
    timeRepresentative,Mrep,thetaRep,cfg);
theoryRepresentative = obliqueShockTheory(Mrep,thetaRep,cfg.gamma);

figures = plotObliqueComparisons( ...
    T,spaceRepresentative,timeRepresentative,cfg);

study.settings = cfg;
study.table = T;
study.representative.space = spaceRepresentative;
study.representative.time = timeRepresentative;
study.representative.theory = theoryRepresentative;
study.figures = figures;

if cfg.saveResults
    if ~exist(cfg.outputDirectory,'dir'); mkdir(cfg.outputDirectory); end
    writetable(T,fullfile(cfg.outputDirectory,'oblique_shock_comparison.csv'))
    savedStudy = study;
    savedStudy.figures = gobjects(0);
    save(fullfile(cfg.outputDirectory,'oblique_shock_comparison.mat'), ...
        'savedStudy','-v7.3')
    for k = 1:numel(figures)
        if isgraphics(figures(k))
            exportgraphics(figures(k),fullfile(cfg.outputDirectory, ...
                sprintf('oblique_comparison_%02d.png',k)),'Resolution',220)
        end
    end
end
end
