function [GND, rObsMat] = initializeGroundNetwork(gndLocationMat, SensorParameters, t_0)
% INITIALIZEGROUNDNETWORK Ground sensor sites as observers rotating with the Earth.
%
%   [GND, rObsMat] = initializeGroundNetwork(gndLocationMat, SensorParameters)
%   [GND, rObsMat] = initializeGroundNetwork(gndLocationMat, SensorParameters, t_0)
%
%   Each site is placed on the spherical Earth (R_E) and converted to ECI at
%   t_0 with velocity omega_E x r.
%
%   Inputs:
%     gndLocationMat   - (S,2) [longitude, latitude] [rad]
%     SensorParameters - copied to every site (getStandardRadar)
%     t_0              - epoch [s], default 0
%
%   Outputs:
%     GND     - (1,S) structs: t_0, lonLat, SensorParameters, r0_sph,
%               r0_ECEF, r0_ECI [km], v0 [km/s], x0 and pointing fields
%     rMat    - (S,3) ECI positions at t_0 [km]
%
%   See also propagateGroundNetwork, getRandomGroundLocations.
    arguments
        gndLocationMat
        SensorParameters
        t_0 = 0
    end
    R = initializeAstronomicalConstants().R_E;
    OM = initializeAstronomicalConstants().OM_E;
    om = [0, 0, OM]';
    for k = 1:size(gndLocationMat, 1)
        GND(k).t_0 = t_0;
        GND(k).lonLat = gndLocationMat(k, :);
        GND(k).SensorParameters = SensorParameters;
        GND(k).r0_sph = [R, GND(k).lonLat]';
        GND(k).r0_ECEF = convertRaDecToPosition(GND(k).r0_sph');
        DCM_ECEF2ECI = getRotationMatrixECEFToECI(t_0);
        GND(k).r0_ECI = DCM_ECEF2ECI * GND(k).r0_ECEF;
        GND(k).v0 = cross(om, GND(k).r0_ECI);
        GND(k).x0 = [GND(k).r0_ECI; GND(k).v0];
    end
    GND = setInitialPointingDirections(0, GND);
    rObsMat = getConstellationPositionMatrix(GND);
end