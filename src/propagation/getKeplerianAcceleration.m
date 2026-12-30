function a = getKeplerianAcceleration(x, CONST)
% GETKEPLERIANACCELERATION Two-body (point-mass) gravitational acceleration.
%
%   a = getKeplerianAcceleration(x) returns -mu * r / |r|^3 for the Earth.
%   a = getKeplerianAcceleration(x, CONST) uses CONST.MU_E.
%
%   Inputs:
%     x     - (6,1) or (3,1) ECI state; only x(1:3) = r [km] is used
%     CONST - constants structure; uses CONST.MU_E [km^3/s^2]
%
%   Outputs:
%     a     - (3,1) ECI acceleration [km/s^2]
%
%   See also buildAccelerationModel, getPerturbationJ2, getPerturbationDrag.
    arguments
        x
        CONST = initializeAstronomicalConstants
    end
    a = - CONST.MU_E / norm(x(1:3))^3 .* x(1:3, 1);
end
