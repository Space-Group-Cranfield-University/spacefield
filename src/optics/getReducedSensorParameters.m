function SensorParameters = getReducedSensorParameters(FOV, sensorType, radarType)
% GETREDUCEDSENSORPARAMETERS Sensor parameters used by the coverage and tasking code.
%
%   SP = getReducedSensorParameters() optical sensor with an 8.1 deg FOV.
%   SP = getReducedSensorParameters(FOV)
%   SP = getReducedSensorParameters(FOV, "radar", radarType) returns
%   getStandardRadar(radarType).
%
%   Optical fields: V_lim = 14.6, alpha_e = alpha_s = 15 deg (Earth and Sun
%   exclusion), FOV and halfFOV [rad], sigma = 8.3 arcsec [rad], sensorType,
%   R_H = 6471 km (Earth radius plus 100 km atmosphere), maxSlewAngle, minEl
%   and maxEl (getStandardGreedyOptions), orbitalFractionWellTracked = 0.5,
%   pointingDirBody = [0 0]'.
%
%   Inputs:
%     FOV        - full field of view [rad]
%     sensorType - "optical" (default) or "radar"
%     radarType  - passed to getStandardRadar (required for radar)
%
%   Outputs:
%     SP         - sensor parameter struct
%
%   History:
%     2026-12-30: "radar" without radarType raises an error (it warned
%     and then failed because the output was never assigned).
%
%   See also getStandardRadar, getStandardGreedyOptions,
%   isTargetVisibleToObserver_FOR.
    arguments
        FOV = deg2rad(8.1)
        sensorType = "optical"
        radarType = ""
    end
    if sensorType == "radar" && radarType ~= ""
        SensorParameters = getStandardRadar(radarType);
    elseif sensorType == "radar"
        error("spacefield:optics:missingRadarType", ...
            "getReducedSensorParameters: a radar sensor needs radarType (third argument).");
    else
        SensorParameters.V_lim = 14.6;
        SensorParameters.alpha_e = deg2rad(15);
        SensorParameters.alpha_s = SensorParameters.alpha_e;
        SensorParameters.FOV = FOV;
        SensorParameters.halfFOV = SensorParameters.FOV / 2;
        SensorParameters.sigma = convertArcsecToRad(8.3);
        SensorParameters.sensorType = "optical";
        SensorParameters.R_H = initializeAstronomicalConstants().R_E + 100;
        SensorParameters.maxSlewAngle = getStandardGreedyOptions().maxSlewAngle;
        SensorParameters.minEl = getStandardGreedyOptions().minEl;
        SensorParameters.maxEl = getStandardGreedyOptions().maxEl;
        SensorParameters.orbitalFractionWellTracked = 0.5;
        SensorParameters.pointingDirBody = [0 0]';
    end
end