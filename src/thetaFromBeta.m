function theta = thetaFromBeta(M,beta,gam)
num = 2*cot(beta).*(M^2*sin(beta).^2-1);
den = M^2*(gam+cos(2*beta))+2;
theta = atan(num./den);
end
