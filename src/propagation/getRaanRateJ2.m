function dOm = getRaanRateJ2(kep, CONST)
% GETRAANRATEJ2 Secular RAAN drift rate due to J2.
%
%   dOm = getRaanRateJ2(kep) returns -1.5 J2 (R/p)^2 n cos(i), p = a (1 - e^2).
%   dOm = getRaanRateJ2(kep, CONST) uses CONST.J2, CONST.MU_E, CONST.R_E_NORAD.
%
%   Inputs:
%     kep   - (6,1) Keplerian elements [a km; e; i rad; ...]; uses a, e, i
%     CONST - constants structure
%
%   Outputs:
%     dOm   - (1,1) RAAN rate [rad/s]
%
%   See also getAopRateJ2, getPerturbationJ2, propagateConstellation.
    arguments
        kep
        CONST = initializeAstronomicalConstants
    end
    n = getMeanMotion(kep(1), CONST.MU_E);
    dOm = - 1.5 * CONST.J2 * CONST.R_E_NORAD^2 * n * cos(kep(3)) /  ( kep(1) * (1 - kep(2)^2) )^2;
end
