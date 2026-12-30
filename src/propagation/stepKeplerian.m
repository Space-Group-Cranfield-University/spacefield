function xNext = stepKeplerian(xPrev, deltaT, mu)
% STEPKEPLERIAN Propagate an ECI state over deltaT with two-body dynamics.
%
%   xNext = stepKeplerian(xPrev, deltaT) converts to Keplerian elements,
%   advances the mean anomaly by n*deltaT (wrapped to [0, 2 pi)), solves Kepler's equation and
%   converts back.
%   xNext = stepKeplerian(xPrev, deltaT, mu) uses the given mu.
%
%   Inputs:
%     xPrev  - (6,1) ECI state [km, km/s], elliptical orbit
%     deltaT - (1,1) time step [s] (negative values propagate backwards)
%     mu     - (1,1) gravitational parameter [km^3/s^2]
%
%   Outputs:
%     xNext  - (6,1) ECI state [km, km/s]
%
%   Accuracy:
%     Round-trip conversion error about 1e-10 relative (see
%     KeplerianConversionsTest). Used as the UKF process model.
%
%   See also convertCartToKep, convertKepToCart, convertAnomalyM2E.
    arguments
        xPrev
        deltaT
        mu = initializeAstronomicalConstants().MU_E
    end
    kepPrev = convertCartToKep(xPrev, mu);
    n = getMeanMotion(kepPrev(1), mu);
    M_prev = convertAnomalyv2M(kepPrev(6), kepPrev(2));
    M_next = mod( M_prev + n * deltaT, 2*pi );
    kepNext = kepPrev;
    kepNext(6) = convertAnomalyM2v(M_next, kepNext(2));
    xNext = convertKepToCart(kepNext, mu);
end