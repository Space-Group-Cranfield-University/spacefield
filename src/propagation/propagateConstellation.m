function Constellation = propagateConstellation(timeVec, Constellation, includeJ2, CONST)
% PROPAGATECONSTELLATION Propagate circular observer orbits over a time grid.
%
%   Constellation = propagateConstellation(timeVec, Constellation) advances
%   the true anomaly of each satellite at constant rate 2*pi/T and drifts
%   RAAN at the secular J2 rate (getRaanRateJ2).
%   Constellation = propagateConstellation(timeVec, Constellation, false)
%   propagates with Keplerian dynamics only.
%
%   Inputs:
%     timeVec       - (1,N) times from the epoch of .kep [s]
%     Constellation - (1,S) struct array with fields .kep (6,1) Keplerian
%                     elements [a km, e, i, RAAN, AoP, true anomaly rad]
%                     and .T orbital period [s]
%     includeJ2     - logical, default true (since 5eb9204; false before)
%     CONST         - constants structure, default initializeAstronomicalConstants()
%
%   Outputs:
%     Constellation - same struct array with field .xMat (N,6) ECI states
%                     [km, km/s], one row per time step
%
%   Assumptions:
%     Circular (or quasi-circular) orbits: mean and true anomaly are
%     advanced as if equal. States always start from .kep; a field .x0 is
%     not read.
%
%   History:
%     Before 2026-12-29 the J2 branch added one step of drift to the argument
%     of perigee (kep(5)) instead of the accumulated drift to RAAN,
%     and a CONST input was ignored.
%
%   See also initializeWalkerConstellation, getRaanRateJ2, convertKepToCart.
    arguments
        timeVec
        Constellation
        includeJ2 = 1
        CONST = initializeAstronomicalConstants
    end
    validateObservers(Constellation, [], ["kep", "T"]);
    if includeJ2
        Constellation = propagateConstellationJ2(timeVec, Constellation, CONST);
    else
        Constellation = propagateConstellationKeplerian(timeVec, Constellation, CONST.MU_E);
    end
end

function Constellation = propagateConstellationKeplerian(timeVec, Constellation, mu)
    for iSat = 1:size(Constellation, 2)
        T = Constellation(iSat).T;
        thetaVec = 2*pi * timeVec / T;
        Constellation(iSat).xMat = zeros(size(thetaVec, 2), 6);
        for iTheta = 1:size(thetaVec, 2) 
            currentKep = [Constellation(iSat).kep(1:5, 1); Constellation(iSat).kep(6, 1) + thetaVec(iTheta)];
            Constellation(iSat).xMat(iTheta, :) = convertKepToCart(currentKep, mu)';
        end
    end
end

function Constellation = propagateConstellationJ2(timeVec, Constellation, CONST)
    % Mean-element propagation: RAAN drifts at the secular J2 rate and the true anomaly advances at 2*pi/T,
    % both accumulated from the epoch of .kep.
    for iSat = 1:size(Constellation, 2)
        kep0 = Constellation(iSat).kep(:);
        T = Constellation(iSat).T;
        raanRate_radps = getRaanRateJ2(kep0, CONST);
        Constellation(iSat).xMat = zeros(size(timeVec, 2), 6);
        for iTime = 1:size(timeVec, 2)
            currentKep = kep0;
            currentKep(4) = kep0(4) + raanRate_radps * timeVec(iTime);
            currentKep(6) = kep0(6) + 2*pi * timeVec(iTime) / T;
            Constellation(iSat).xMat(iTime, :) = convertKepToCart(currentKep, CONST.MU_E)';
        end
    end
end
