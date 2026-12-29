function orbitalPeriod = computeOrbitalPeriod(a, mu)
% COMPUTEORBITALPERIOD Keplerian orbital period T = 2 pi sqrt(a^3 / mu).
%
%   orbitalPeriod = computeOrbitalPeriod(a) uses the Earth's mu.
%   orbitalPeriod = computeOrbitalPeriod(a, mu)
%
%   Inputs:
%     a  - (1,1) semi-major axis [km] (scalar only: uses a^1.5)
%     mu - (1,1) gravitational parameter [km^3/s^2]
%
%   Outputs:
%     orbitalPeriod - (1,1) period [s]
%
%   See also getMeanMotion.
    if nargin < 2
        mu = initializeAstronomicalConstants().MU_E;
    end
    orbitalPeriod = 2*pi / sqrt(mu) * a^1.5;

end