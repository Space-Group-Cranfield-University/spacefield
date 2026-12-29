function TRG = propagateTargetPopulation(timeVec, TRG, Forces, CONST, PropagationOptions)
% PROPAGATETARGETPOPULATION Numerically propagate target orbits with perturbations.
%
%   TRG = propagateTargetPopulation(timeVec, TRG) integrates two-body + J2 +
%   drag (B = 0.01 m^2/kg) with ode45 for every target, in parallel (parfor).
%   TRG = propagateTargetPopulation(timeVec, TRG, Forces, CONST, PropagationOptions)
%
%   Inputs:
%     timeVec            - (1,N) output times, timeVec(1) = epoch of .x0 [s]
%     TRG                - (1,T) struct array with field .x0 (6,1) ECI
%                          state [km, km/s]
%     Forces             - see buildAccelerationModel
%     CONST              - constants structure
%     PropagationOptions - odeset options, default RelTol = AbsTol = 1e-10
%
%   Outputs:
%     TRG                - same struct array with field .xMat (N,6) ECI
%                          states [km, km/s]
%
%   See also buildAccelerationModel, ode45.
    if nargin < 5
        PropagationOptions = odeset('RelTol',1e-10,'AbsTol',1e-10);
    end
    if nargin < 4
        CONST = initializeAstronomicalConstants;
    end
    if nargin < 3
        Forces.Model(1) = "J2";
        Forces.Model(2) = "atmospheric-drag";
        Forces.B = 0.01;
    end
    
    a = buildAccelerationModel(Forces, CONST);
    dynamicsFunction = @(x) [x(4:6, 1); a(x)];
    parfor k = 1:size(TRG, 2)
        [~, xMat] = ode45(@(t, x) dynamicsFunction(x), timeVec, TRG(k).x0, PropagationOptions);
        TRG(k).xMat = xMat;
    end
end