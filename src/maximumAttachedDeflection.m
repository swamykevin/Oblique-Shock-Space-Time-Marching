function [thetaMaxDeg,betaAtMaxDeg] = maximumAttachedDeflection(M,gam)
mu = asin(1/M);
beta = linspace(mu+1e-7,pi/2-1e-7,30000);
theta = thetaFromBeta(M,beta,gam);
[thetaMax,k] = max(theta);
thetaMaxDeg = rad2deg(thetaMax);
betaAtMaxDeg = rad2deg(beta(k));
end
