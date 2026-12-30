function validateObservers(OBS, nSteps, requiredFields)
% VALIDATEOBSERVERS Check an observer struct array before using it.
%
%   validateObservers(OBS, nSteps, requiredFields) raises an error naming
%   the field and the element when a required field is missing, empty or of
%   the wrong size. nSteps = [] skips the check on the number of time steps.
%
%   Observer fields (one struct per satellite or ground station):
%     Description (constant)
%       kep              (6,1) a [km], e, i, RAAN, AoP, true anomaly [rad]
%       T                (1,1) orbital period [s]
%       x0               (6,1) initial ECI state [km, km/s]
%       SensorParameters (1,K) struct with sensorType "optical" or "radar"
%                        (see getReducedSensorParameters, getStandardRadar)
%     Trajectory (set by propagateConstellation, propagateGroundNetwork)
%       xMat             (N,6) ECI states [km, km/s], one row per time step
%     Pointing (set by setInitialPointingDirections, changed by the tasking)
%       pointingMat      (N,3) unit pointing directions in pointingFrame
%                        (row 1 is enough: tasking fills the others)
%       pointingAzElMat  (N,2) azimuth, elevation [rad]
%       pointingFrame    "Local", "LVLH" or "ECI"
%
%   Errors:
%     spacefield:validation:notStruct, spacefield:validation:missingField,
%     spacefield:validation:wrongSize, spacefield:validation:unknownSensorType
%
%   See also validateTargets, simulateNetwork.
    arguments
        OBS
        nSteps
        requiredFields (1,:) string
    end
    sizes = struct("kep", [6, NaN], "T", [1, 1], "x0", [6, NaN], ...
        "xMat", [NaN, 6], "pointingMat", [NaN, 3], "pointingAzElMat", [NaN, 2]);
    checkStructFields("OBS", OBS, requiredFields, sizes);
    if ~isempty(nSteps) && any(requiredFields == "xMat")
        checkNumberOfSteps("OBS", OBS, "xMat", nSteps);
    end
    if any(requiredFields == "SensorParameters")
        for k = 1:numel(OBS)
            for m = 1:numel(OBS(k).SensorParameters)
                if ~isfield(OBS(k).SensorParameters, "sensorType") || ...
                        ~any(strcmp(OBS(k).SensorParameters(m).sensorType, ["optical", "radar"]))
                    error("spacefield:validation:unknownSensorType", ...
                        "OBS(%d).SensorParameters(%d).sensorType must be ""optical"" or ""radar"".", k, m);
                end
            end
        end
    end
end
