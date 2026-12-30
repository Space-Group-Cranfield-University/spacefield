function OBS = setConstellationSensors(OBS, SensorParameters)
% SETCONSTELLATIONSENSORS Copies sensor parameters to every satellite.
%
%   OBS = setConstellationSensors(OBS) uses getReducedSensorParameters.
%   OBS = setConstellationSensors(OBS, SensorParameters)
    arguments
        OBS
        SensorParameters = getReducedSensorParameters
    end
    for k = 1:size(OBS, 2)
        OBS(k).SensorParameters = SensorParameters;
    end
end