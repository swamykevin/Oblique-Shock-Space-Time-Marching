function theory = obliqueShockTheory(M1,thetaDeg,gam)
% Weak attached oblique-shock solution.

theta = deg2rad(thetaDeg);
[thetaMaxDeg,betaMaxDeg] = maximumAttachedDeflection(M1,gam);
if thetaDeg >= thetaMaxDeg
    error('theta = %.3f deg is detached for M1 = %.3f.',thetaDeg,M1)
end

mu = asin(1/M1);
betaPeak = deg2rad(betaMaxDeg);
fun = @(beta) thetaFromBeta(M1,beta,gam)-theta;
beta = fzero(fun,[mu+1e-8,betaPeak-1e-8]); % weak root

Mn1 = M1*sin(beta);
p2p1 = 1+2*gam/(gam+1)*(Mn1^2-1);
rho2rho1 = (gam+1)*Mn1^2/((gam-1)*Mn1^2+2);
T2T1 = p2p1/rho2rho1;
Mn2 = sqrt((1+(gam-1)*Mn1^2/2)/(gam*Mn1^2-(gam-1)/2));
M2 = Mn2/sin(beta-theta);


theory.M1 = M1;
theory.thetaDeg = thetaDeg;
theory.betaDeg = rad2deg(beta);
theory.Mn1 = Mn1;
theory.M2 = M2;
theory.p2p1 = p2p1;
theory.rho2rho1 = rho2rho1;
theory.T2T1 = T2T1;
theory.thetaMaxDeg = thetaMaxDeg;
end
