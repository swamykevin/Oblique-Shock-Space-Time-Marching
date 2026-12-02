function T = runObliqueSweep(cfg)
%RUNOBLIQUESWEEP Compare both numerical methods with weak-shock theory.

rows = struct([]);
k = 0;
caseNumber = 0;
numberOfCases = numel(cfg.MachList)*numel(cfg.wedgeAngleListDeg);

for M1 = cfg.MachList(:).'
    [thetaMaxDeg,~] = maximumAttachedDeflection(M1,cfg.gamma);
    for thetaDeg = cfg.wedgeAngleListDeg(:).'
        caseNumber = caseNumber+1;
        fprintf('\nCase %d/%d | M_inf = %.2f | wedge angle = %.1f deg\n', ...
            caseNumber,numberOfCases,M1,thetaDeg)
        if thetaDeg >= thetaMaxDeg-cfg.attachmentSafetyDeg
            fprintf('Skipping detached/near-detached case M1=%.2f, theta=%.2f deg.\n', ...
                M1,thetaDeg)
            continue
        end

        theory = obliqueShockTheory(M1,thetaDeg,cfg.gamma);
        space = emptyMeasurement;
        time = emptyMeasurement;
        spaceStatus = "not run";
        timeStatus = "not run";

        if cfg.runSpaceSweep
            fprintf('  Space marching\n')
            try
                sol = solveObliqueSpaceMarching(M1,thetaDeg,cfg);
                space = measureWedgeSolution(sol,M1,thetaDeg,cfg);
                spaceStatus = "OK";
            catch ME
                spaceStatus = "FAILED: "+string(ME.message);
                warning('Space case M=%.2f theta=%.2f failed: %s', ...
                    M1,thetaDeg,ME.message)
            end
        end

        if cfg.runTimeSweep
            fprintf('  Pseudo-time marching\n')
            try
                sol = solveObliqueTimeMarching(M1,thetaDeg,cfg);
                time = measureWedgeSolution(sol,M1,thetaDeg,cfg);
                timeStatus = "OK";
            catch ME
                timeStatus = "FAILED: "+string(ME.message);
                warning('Time case M=%.2f theta=%.2f failed: %s', ...
                    M1,thetaDeg,ME.message)
            end
        end

        k = k+1;
        rows(k).M1 = M1;
        rows(k).thetaDeg = thetaDeg;
        rows(k).thetaMaxDeg = thetaMaxDeg;
        rows(k).betaTheory = theory.betaDeg;
        rows(k).betaSpace = space.betaDeg;
        rows(k).betaTime = time.betaDeg;
        rows(k).M2Theory = theory.M2;
        rows(k).M2Space = space.M2;
        rows(k).M2Time = time.M2;
        rows(k).p2p1Theory = theory.p2p1;
        rows(k).p2p1Space = space.p2p1;
        rows(k).p2p1Time = time.p2p1;
        rows(k).T2T1Theory = theory.T2T1;
        rows(k).T2T1Space = space.T2T1;
        rows(k).T2T1Time = time.T2T1;
        rows(k).rho2rho1Theory = theory.rho2rho1;
        rows(k).rho2rho1Space = space.rho2rho1;
        rows(k).rho2rho1Time = time.rho2rho1;
        rows(k).spaceStatus = spaceStatus;
        rows(k).timeStatus = timeStatus;
    end
end

if isempty(rows)
    error('runObliqueSweep:NoCases','The selected sweep contains no attached cases.')
end
T = struct2table(rows);
end

function m = emptyMeasurement
m.betaDeg = NaN;
m.M2 = NaN;
m.p2p1 = NaN;
m.T2T1 = NaN;
m.rho2rho1 = NaN;
end
