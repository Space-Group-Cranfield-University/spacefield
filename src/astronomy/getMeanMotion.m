function n = getMeanMotion(a, mu)
% GETMEANMOTION Keplerian mean motion n = sqrt(mu / a^3).
%
%   n = getMeanMotion(a) uses the Earth's gravitational parameter.
%   n = getMeanMotion(a, mu)
%
%   Inputs:
%     a  - (1,1) semi-major axis [km], or a (6,1)/(1,6) Keplerian vector
%          whose first element is a
%     mu - (1,1) gravitational parameter [km^3/s^2]
%
%   Outputs:
%     n  - (1,1) mean motion [rad/s]
%
%   Assumptions:
%     Any input with 6 elements is taken as a Keplerian vector; other
%     inputs must be scalar.
%
%   See also computeOrbitalPeriod.
    arguments
        a
        mu = initializeAstronomicalConstants().MU_E
    end
    if max(size(a)) == 6
        n = sqrt(mu / a(1)^3);
    else
        n = sqrt(mu/a^3);
    end
end