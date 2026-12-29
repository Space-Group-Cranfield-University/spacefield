function Constellation = propagateConstellation(timeVec, Constellation, includeJ2, CONST)
% PROPAGATECONSTELLATION Propagate circular observer orbits over a time grid.
%
%   Constellation = propagateConstellation(timeVec, Constellation) advances
%   the true anomaly of each satellite at constant rate 2*pi/T (Keplerian).
%   Constellation = propagateConstellation(timeVec, Constellation, includeJ2)
%   adds a J2 RAAN correction when includeJ2 is true (see Known issues).
%
%   Inputs:
%     timeVec       - (1,N) times from the epoch of .kep [s]
%     Constellation - (1,S) struct array with fields .kep (6,1) Keplerian
%                     elements [km, -, rad x4] and .T orbital period [s];
%                     the J2 branch also reads .a and .in
%     includeJ2     - logical, default false
%     CONST         - constants structure (see Known issues)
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
%   Known issues (see tests/README.md):
%     The J2 branch applies one time step of RAAN drift at every step
%     instead of the drift accumulated since the epoch, so RAAN does not
%     precess. A CONST passed as fourth input is ignored (nargin < 5 test).
%
%   See also initializeWalkerConstellation, getRaanRateJ2, convertKepToCart.
    if nargin < 3
        includeJ2 = 1;
    end
    if nargin < 5
        CONST = initializeAstronomicalConstants;
    end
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
    dt = timeVec(2) - timeVec(1);
    for iSat = 1:size(Constellation, 2)
        Constellation(iSat).xMat = zeros(size(timeVec, 2), 6);
        in = Constellation(iSat).in;
        a = Constellation(iSat).a;
        T = Constellation(iSat).T;
        thetaVec = 2*pi * timeVec / T;
        n = 2 * pi / T;
        for iTheta = 1:size(thetaVec, 2)
            currentKep = [Constellation(iSat).kep(1:5, 1); Constellation(iSat).kep(6, 1) + thetaVec(iTheta)];
            Om = currentKep(5);
            dOm = getRaanRateJ2(currentKep, CONST);
            Om = Om + dOm * dt;
            currentKep(5) = Om;
            Constellation(iSat).xMat(iTheta, :) = convertKepToCart(currentKep, CONST.MU_E)';
        end
    end
end