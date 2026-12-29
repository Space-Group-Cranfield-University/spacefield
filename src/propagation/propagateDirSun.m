function dirSunMat = propagateDirSun(timeVec, dirSun0, Constants)
% PROPAGATEDIRSUN Sun direction in ECI over time (circular Earth orbit).
%
%   dirSunMat = propagateDirSun(timeVec, dirSun0) rotates the initial Sun
%   direction dirSun0 at the mean rate OM_S in the ecliptic plane.
%   dirSunMat = propagateDirSun(timeVec, dirSun0, Constants)
%
%   Inputs:
%     timeVec   - (1,N) times from the epoch of dirSun0 [s]
%     dirSun0   - (3,1) unit vector Earth -> Sun in ECI at timeVec = 0
%     Constants - constants structure; uses ECL [rad] and OM_S [rad/s]
%
%   Outputs:
%     dirSunMat - (N,3) unit vectors Earth -> Sun in ECI
%
%   Assumptions:
%     Circular heliocentric orbit, constant obliquity, ECI x axis along the
%     equinox line. Warns if dirSun0 is not in the (code's) ecliptic plane.
%
%   Known issues (see tests/README.md):
%     The obliquity rotation has the wrong sign: the propagated Sun reaches
%     declination +23.4 deg a quarter year after dirSun0 = [-1 0 0]
%     (true value -23.4 deg). Starting from [-1 0 0] therefore reproduces
%     the declination history of a start at the March equinox, with the
%     right ascension shifted by 180 deg.
%
%   See also isEclipsed, getSeasonalCoverage.
    % Simple function for propagating Sun direction (circular orbit assumption)
    % ECL   : ecliptic frame (inertial, ecliptic plane)
    % HCI   : heliocentric inertial frame (inertial, equatorial plane)
    % ECI   : Earth-centred inertial frame
    if nargin < 3
        Constants = initializeAstronomicalConstants;
    end

    th = - Constants.ECL; % Ecliptic angle (Earth-Sun is -23.4°)
    N_t = size(timeVec, 2);

    % DCM rotating ECL to HCI
    dcmEclToHci = [1 0 0; 0 cos(th) -sin(th); 0 sin(th) cos(th)];

    dirSunMat = nan(N_t, 3);
    dirEarthEcl0 = - dcmEclToHci' * dirSun0;
    if abs(dirEarthEcl0(3)) > 1e-5
        warning("Sun does not lie on ecliptic.")
    end
    theta0 = atan2(dirEarthEcl0(2),dirEarthEcl0(1));
    for k = 1:N_t
        % Earth direction in ECL
        dirEarthEclX = cos(theta0 + Constants.OM_S*timeVec(k));
        dirEarthEclY = sin(theta0 + Constants.OM_S*timeVec(k));
        dirEarthEcl = [dirEarthEclX dirEarthEclY 0]';

        % Sun direction in ECI
         dirSunTemp = - dcmEclToHci * dirEarthEcl;
         dirSunMat(k,:) = dirSunTemp';
    end
end