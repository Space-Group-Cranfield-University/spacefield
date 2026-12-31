function xNext = stepJ2(xPrev, deltaT, CONST)
% STEPJ2 Propagate ECI states over deltaT with two-body and J2 gravity.
%
%   xNext = stepJ2(xPrev, deltaT) integrates the osculating states with
%   fourth-order Runge-Kutta steps of at most 30 s.
%   xNext = stepJ2(xPrev, deltaT, CONST) uses CONST.MU_E, .J2, .R_E_NORAD.
%
%   Inputs:
%     xPrev  - (6,N) ECI states [km, km/s], one per column
%     deltaT - (1,1) time step [s] (negative values propagate backwards)
%     CONST  - constants structure
%
%   Outputs:
%     xNext  - (6,N) ECI states [km, km/s]
%
%   Accuracy:
%     In low Earth orbit, about 2 m after 1.5 h of 30 s steps against
%     ode45 with tolerance 1e-12 (PropagatorTest). Used as the UKF process
%     model; same J2 acceleration as getPerturbationJ2.
%
%   See also stepKeplerian, getPerturbationJ2, estimateTargetState.
    if nargin < 3
        CONST = initializeAstronomicalConstants();
    end
    nSteps = max(1, ceil(abs(deltaT) / 30));
    dt = deltaT / nSteps;
    xNext = xPrev;
    for k = 1:nSteps
        k1 = stateRate(xNext, CONST);
        k2 = stateRate(xNext + dt/2 * k1, CONST);
        k3 = stateRate(xNext + dt/2 * k2, CONST);
        k4 = stateRate(xNext + dt * k3, CONST);
        xNext = xNext + dt/6 * (k1 + 2*k2 + 2*k3 + k4);
    end
end

function dx = stateRate(x, CONST)
% Time derivative of the states under two-body and J2 gravity.
    r = sqrt(sum(x(1:3, :).^2, 1));
    zRatio = 5 * x(3, :).^2 ./ r.^2;
    kJ2 = -1.5 * CONST.J2 * CONST.MU_E * CONST.R_E_NORAD^2 ./ r.^5;
    a = -CONST.MU_E ./ r.^3 .* x(1:3, :) + kJ2 .* ...
        [x(1, :) .* (1 - zRatio); x(2, :) .* (1 - zRatio); x(3, :) .* (3 - zRatio)];
    dx = [x(4:6, :); a];
end
