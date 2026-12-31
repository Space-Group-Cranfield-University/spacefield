function kep_next = propagateJ2Simplified(dt, n, kep_prev, CONST)
% PROPAGATEJ2SIMPLIFIED Advance Keplerian elements with secular J2 drift.
%
%   kepNext = propagateJ2Simplified(dt, n, kepPrev) advances the mean anomaly
%   by n*dt and the RAAN and argument of perigee by their secular J2 rates.
%   kepNext = propagateJ2Simplified(dt, n, kepPrev, CONST) uses the given constants.
%
%   Inputs:
%     dt      - (1,1) time step [s]
%     n       - (1,1) mean motion [rad/s]
%     kepPrev - (6,1) Keplerian elements [a km; e; i; RAAN; AoP; true
%               anomaly], angles in rad
%     CONST   - constants structure
%
%   Outputs:
%     kepNext - same size as kepPrev; RAAN and AoP wrapped to [0, 2 pi)
%
%   Assumptions:
%     a, e and i stay constant. The J2 drift of the mean anomaly is not
%     included.
%
%   See also getRaanRateJ2, getAopRateJ2, getMeanMotion.
    arguments
        dt
        n
        kep_prev
        CONST = initializeAstronomicalConstants
    end
    kep_next = kep_prev;
    M_prev = convertAnomalyv2M(kep_prev(end), kep_prev(2));
    M_next = mod(M_prev + n * dt, 2*pi);
    kep_next(end) = convertAnomalyM2v(M_next, kep_prev(2));
    kep_next(4) = mod( kep_next(4) + getRaanRateJ2(kep_prev, CONST) * dt, 2*pi);
    kep_next(5) = mod( kep_next(5) + getAopRateJ2(kep_prev, CONST) * dt, 2*pi);
end