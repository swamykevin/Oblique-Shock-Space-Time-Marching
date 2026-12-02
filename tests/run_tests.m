function tests = run_tests
%RUN_TESTS MATLAB unit tests for theory and both solver entry points.
tests = functiontests(localfunctions);
end

function testObliqueTheoryZeroTurn(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'src'))
th = obliqueShockTheory(3.0,1e-5,1.4);
verifyEqual(testCase,th.betaDeg,asind(1/3),'AbsTol',5e-4)
verifyEqual(testCase,th.p2p1,1,'AbsTol',2e-6)
end

function testObliqueTheoryReferenceCase(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'src'))
th = obliqueShockTheory(3.0,10.0,1.4);
verifyEqual(testCase,th.betaDeg,27.3826906213,'AbsTol',1e-9)
verifyEqual(testCase,th.M2,2.50500068215,'AbsTol',1e-10)
verifyEqual(testCase,th.p2p1,2.05447215305,'AbsTol',1e-10)
verifyEqual(testCase,th.T2T1,1.24168201458,'AbsTol',1e-10)
verifyEqual(testCase,th.rho2rho1,1.65458799349,'AbsTol',1e-10)
end

function testSpaceMarchingUniformPlate(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'src'))
cfg = defaultObliqueConfig(struct('ny',31,'Lx',0.35,'H',1, ...
    'xVertex',0.10,'spaceDisplayEvery',0));
sol = solveObliqueSpaceMarching(2.5,0,cfg);
verifyLessThan(testCase,max(abs(sol.Mach(:)-2.5)),1e-9)
verifyTrue(testCase,all(isfinite(sol.rho(:))))
end

function testTimeMarchingPhysical(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(root,'src'))
cfg = defaultObliqueConfig(struct('nx',41,'ny',31, ...
    'maximumIterations',20,'minimumIterations',20,'displayEvery',1000));
sol = solveObliqueTimeMarching(2.5,5,cfg);
verifyTrue(testCase,all(isfinite(sol.Mach(:))))
verifyGreaterThan(testCase,min(sol.p(:)),0)
end
