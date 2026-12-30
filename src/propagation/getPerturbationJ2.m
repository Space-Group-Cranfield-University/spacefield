function a = getPerturbationJ2(x, CONST)
% GETPERTURBATIONJ2 Acceleration due to Earth oblateness (J2 zonal term).
%
%   a = getPerturbationJ2(x) returns the J2 perturbing acceleration at the
%   ECI position x(1:3).
%   a = getPerturbationJ2(x, CONST) uses CONST.J2, CONST.MU_E, CONST.R_E_NORAD.
%
%   Inputs:
%     x     - (6,1) or (3,1) ECI state; only x(1:3) = r [km] is used
%     CONST - constants structure
%
%   Outputs:
%     a     - (3,1) ECI perturbing acceleration [km/s^2]
%
%   Assumptions:
%     ECI z axis aligned with the Earth spin axis. Reference radius is
%     R_E_NORAD = 6378.135 km, not the mean radius R_E.
%
%   Reference: Vallado, Fundamentals of Astrodynamics and Applications,
%   J2 acceleration in Cartesian coordinates.
%
%   See also buildAccelerationModel, getRaanRateJ2.
    arguments
        x
        CONST = initializeAstronomicalConstants
    end
    R_e = CONST.R_E_NORAD;
    rNorm = norm(x(1:3));
    X = x(1);
    y = x(2);
    z = x(3);
    k = - 1.5 * CONST.J2 * CONST.MU_E * R_e^2 / rNorm^5;
    a = k * ...
        [ X * (1 - 5*z^2/rNorm^2) ; ...
          y * (1 - 5*z^2/rNorm^2) ; ...
          z * (3 - 5*z^2/rNorm^2) ];
end
