function sol = solveObliqueSpaceMarching(Minf,thetaDeg,cfg)
%SOLVEOBLIQUESPACEMARCHING March steady 2-D Euler fluxes downstream in x.
%
% A body-fitted mapping and explicit MacCormack predictor-corrector scheme
% are used. The lower boundary is an inviscid slip wall; the upper boundary
% remains at the freestream state. This method is valid only while the
% streamwise velocity remains supersonic, so detached and strongly subsonic
% downstream cases are intentionally excluded.

gam = cfg.gamma;
gasConstant = 1/gam;       % makes T_inf = 1 for p_inf = 1/gamma
nEta = cfg.ny;
eta = linspace(0,1,nEta).';
deta = 1/(nEta-1);
theta = deg2rad(thetaDeg);

inlet.rho = 1.0;
inlet.p = 1/gam;
inlet.T = 1.0;
inlet.u = Minf;
inlet.v = 0.0;
inlet.V = Minf;
inlet.Mach = Minf;
[F,~] = primitiveToFlux(replicateState(inlet,nEta),gam);
[inletFlux,~] = primitiveToFlux(inlet,gam);

block = 512;
capacity = block;
xStore = zeros(1,capacity);
hStore = zeros(1,capacity);
wallStore = zeros(1,capacity);
machStore = zeros(nEta,capacity);
rhoStore = zeros(nEta,capacity);
pStore = zeros(nEta,capacity);
TStore = zeros(nEta,capacity);
uStore = zeros(nEta,capacity);
vStore = zeros(nEta,capacity);
residualX = zeros(1,capacity);
changes = zeros(4,capacity);

x = 0;
station = 0;
step = 0;
toleranceX = 100*eps(max(cfg.Lx,1));

while true
    station = station+1;
    if station > capacity
        capacity = capacity+block;
        xStore(capacity) = 0;
        hStore(capacity) = 0;
        wallStore(capacity) = 0;
        machStore(:,capacity) = 0;
        rhoStore(:,capacity) = 0;
        pStore(:,capacity) = 0;
        TStore(:,capacity) = 0;
        uStore(:,capacity) = 0;
        vStore(:,capacity) = 0;
        residualX(capacity) = 0;
        changes(:,capacity) = 0;
    end

    state = fluxToPrimitive(F,gam,gasConstant);
    [height,~,~,wallY] = geometryAt(x,theta,cfg);
    soundSpeed = sqrt(gam*state.p./state.rho);
    streamwiseMach = state.u./soundSpeed;

    xStore(station) = x;
    hStore(station) = height;
    wallStore(station) = wallY;
    machStore(:,station) = state.Mach.';
    rhoStore(:,station) = state.rho.';
    pStore(:,station) = state.p.';
    TStore(:,station) = state.T.';
    uStore(:,station) = state.u.';
    vStore(:,station) = state.v.';

    if x >= cfg.Lx-toleranceX
        break
    end
    if step >= cfg.spaceMaximumSteps
        error('solveObliqueSpaceMarching:MaximumSteps', ...
            'Maximum number of x-marching steps was reached.')
    end
    if any(streamwiseMach <= cfg.spaceMinimumStreamwiseMach)
        error('solveObliqueSpaceMarching:NonSupersonicX', ...
            ['Space marching requires u/a > %.4f. The condition failed ', ...
             'at x/L = %.5f.'],cfg.spaceMinimumStreamwiseMach,x/cfg.Lx)
    end

    step = step+1;
    [height,wallSlope,heightSlope] = geometryAt(x,theta,cfg);
    etaX = (-wallSlope-eta*heightSlope)/height;

    machAngle = asin(min(1,max(0,1./state.Mach)));
    characteristicSlope = max(abs(tan(state.flowAngle+machAngle)), ...
                              abs(tan(state.flowAngle-machAngle)));
    dx = cfg.spaceCFL*(height*deta)/max(characteristicSlope);
    dx = min(dx,cfg.Lx-x);
    if x < cfg.xVertex && x+dx > cfg.xVertex
        dx = cfg.xVertex-x;
    end
    if ~(isfinite(dx) && dx > 0)
        error('solveObliqueSpaceMarching:InvalidStep', ...
            'The CFL calculation returned an invalid x step.')
    end

    [~,G] = primitiveToFlux(state,gam);
    predictorDerivative = zeros(4,nEta);
    for j = 1:nEta-1
        predictorDerivative(:,j) = -( ...
            etaX(j)*(F(:,j+1)-F(:,j))/deta + ...
            (G(:,j+1)-G(:,j))/(height*deta));
    end
    predictorDerivative(:,end) = predictorDerivative(:,end-1);
    predictedF = F + dx*predictorDerivative + ...
        spaceDissipation(F,state.p,cfg.spaceArtificialViscosity);

    xNext = x+dx;
    predictedF = applySpaceBoundaries( ...
        predictedF,xNext,theta,cfg,inletFlux,gam,gasConstant);
    predictedState = fluxToPrimitive(predictedF,gam,gasConstant);
    [~,predictedG] = primitiveToFlux(predictedState,gam);

    [heightNext,wallSlopeNext,heightSlopeNext] = ...
        geometryAt(xNext,theta,cfg);
    etaXNext = (-wallSlopeNext-eta*heightSlopeNext)/heightNext;
    correctorDerivative = zeros(4,nEta);
    for j = 2:nEta
        correctorDerivative(:,j) = -( ...
            etaXNext(j)*(predictedF(:,j)-predictedF(:,j-1))/deta + ...
            (predictedG(:,j)-predictedG(:,j-1))/(heightNext*deta));
    end
    correctorDerivative(:,1) = correctorDerivative(:,2);

    newF = 0.5*(F+predictedF+dx*correctorDerivative + ...
        spaceDissipation(predictedF,predictedState.p, ...
        cfg.spaceArtificialViscosity));
    newF = applySpaceBoundaries( ...
        newF,xNext,theta,cfg,inletFlux,gam,gasConstant);

    referenceFlux = max([abs(inletFlux(1)); abs(inletFlux(2)); ...
        inlet.rho*inlet.V^2; abs(inletFlux(4))],eps);
    changes(:,step) = max(abs(newF-F),[],2)./referenceFlux;
    residualX(step) = xNext;
    F = newF;
    x = xNext;

    if cfg.spaceDisplayEvery > 0 && mod(step,cfg.spaceDisplayEvery)==0
        residual = changes(:,step);
        fprintf(['  [SPACE] step %5d | x/L = %.4f | Cont = %.3e | ', ...
                 'X-Mom = %.3e | Y-Mom = %.3e | Energy = %.3e | ', ...
                 'Rmax = %.3e\n'],step,x/cfg.Lx,residual(1), ...
            residual(2),residual(3),residual(4),max(residual))
    end
end

xStore = xStore(1:station);
hStore = hStore(1:station);
wallStore = wallStore(1:station);
machStore = machStore(:,1:station);
rhoStore = rhoStore(:,1:station);
pStore = pStore(:,1:station);
TStore = TStore(:,1:station);
uStore = uStore(:,1:station);
vStore = vStore(:,1:station);
changes = changes(:,1:step);
residualX = residualX(1:step);

X = repmat(xStore,nEta,1);
J = repmat(hStore,nEta,1);
wallY = repmat(wallStore,nEta,1);
Y = wallY+eta.*J;

sol.method = 'Space marching';
sol.Minf = Minf;
sol.thetaDeg = thetaDeg;
sol.gamma = gam;
sol.xi = xStore;
sol.eta = eta;
sol.X = X;
sol.Y = Y;
sol.J = J;
sol.wallY = wallY;
sol.wallSlope = repmat(double(xStore>cfg.xVertex)*tan(theta),nEta,1);
sol.rho = rhoStore;
sol.u = uStore;
sol.v = vStore;
sol.p = pStore;
sol.T = TStore;
sol.Mach = machStore;
sol.freestream = inlet;
sol.diagnostics.coordinate = residualX(:);
sol.diagnostics.coordinateName = 'x/L';
sol.diagnostics.normalizedChange = changes;
sol.residualHistory = max(changes,[],1).';
sol.continuityResidualHistory = changes(1,:).';
sol.xMomentumResidualHistory = changes(2,:).';
sol.yMomentumResidualHistory = changes(3,:).';
sol.energyResidualHistory = changes(4,:).';
sol.iterations = step;
sol.finalResidual = sol.residualHistory(end);
sol.converged = true;
sol.stable = true;
sol.failureMessage = '';
end

function state = replicateState(inlet,n)
state.rho = inlet.rho*ones(1,n);
state.u = inlet.u*ones(1,n);
state.v = inlet.v*ones(1,n);
state.p = inlet.p*ones(1,n);
end

function [height,wallSlope,heightSlope,wallY] = geometryAt(x,theta,cfg)
if x <= cfg.xVertex
    wallY = 0;
    wallSlope = 0;
else
    wallSlope = tan(theta);
    wallY = (x-cfg.xVertex)*wallSlope;
end
height = cfg.H-wallY;
heightSlope = -wallSlope;
if height <= 0.12*cfg.H
    error('solveObliqueSpaceMarching:DomainTooShort', ...
        'The wedge leaves insufficient mapped-domain height.')
end
end

function F = applySpaceBoundaries(F,x,theta,cfg,inletFlux,gam,R)
F(:,end) = inletFlux;
if x <= cfg.xVertex
    F(:,1) = inletFlux;
    return
end

interior = fluxToPrimitive(F(:,2),gam,R);
speed = hypot(interior.u,interior.v);
wall.rho = interior.rho;
wall.p = interior.p;
wall.u = speed*cos(theta);
wall.v = speed*sin(theta);
[wallFlux,~] = primitiveToFlux(wall,gam);
F(:,1) = wallFlux;
end

function D = spaceDissipation(F,p,coefficient)
D = zeros(size(F));
for j = 2:size(F,2)-1
    sensor = coefficient*abs(p(j+1)-2*p(j)+p(j-1))/ ...
        (abs(p(j+1))+2*abs(p(j))+abs(p(j-1))+eps);
    D(:,j) = sensor*(F(:,j+1)-2*F(:,j)+F(:,j-1));
end
end
