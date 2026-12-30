function orbitalPeriod = computeOrbitalPeriod(a, mu)
% COMPUTEORBITALPERIOD Keplerian orbital period T = 2 pi sqrt(a^3 / mu).
%
%   orbitalPeriod = computeOrbitalPeriod(a) uses the Earth's mu.
%   orbitalPeriod = computeOrbitalPeriod(a, mu)
%
%   Inputs:
%     a  - semi-major axis [km], any size
%     mu - (1,1) gravitational parameter [km^3/s^2]
%
%   Outputs:
%     orbitalPeriod - period [s], same size as a
%
%   History:
%     2026-12-30: element-wise power a.^1.5 (a^1.5 errored on vectors).
%
%   See also getMeanMotion.
    arguments
        a
        mu = initializeAstronomicalConstants().MU_E
    end
    orbitalPeriod = 2*pi / sqrt(mu) * a.^1.5;

end