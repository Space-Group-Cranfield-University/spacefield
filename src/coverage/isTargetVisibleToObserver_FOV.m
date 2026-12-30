function bool = isTargetVisibleToObserver_FOV(rTrg, rObs, dirPointing, dirSun, D_t, SensorParameters)
% ISTARGETVISIBLETOOBSERVER_FOV True if a target is in an observer's field of view.
%
%   bool = isTargetVisibleToObserver_FOV(rTrg, rObs, dirPointing, dirSun, D_t)
%   bool = isTargetVisibleToObserver_FOV(..., SensorParameters)
%
%   The target must be within halfFOV of the sensor boresight (dirPointing
%   rotated by SensorParameters.pointingDirBody, see
%   getCompletePointingDirection) and visible in the field of regard.
%
%   Inputs:
%     rTrg, rObs       - (3,1) ECI positions [km]
%     dirPointing      - (3,1) unit pointing direction of the platform (ECI)
%     dirSun           - (3,1) unit Sun direction (ECI)
%     D_t              - target size [m]
%     SensorParameters - struct with halfFOV [rad] and the FOR fields;
%                        pointingDirBody defaults to [0 0]'
%
%   Outputs:
%     bool             - 1 if visible
%
%   See also isWithinFOV, isTargetVisibleToObserver_FOR,
%   getCompletePointingDirection.
    arguments
        rTrg
        rObs
        dirPointing
        dirSun
        D_t
        SensorParameters = getReducedSensorParameters
    end
    bool = 0;
    if ~isfield(SensorParameters, "pointingDirBody")
        for k = 1:size(SensorParameters, 2)
            SensorParameters(k).pointingDirBody = [0 0]';
        end
    end
    if ~isWithinFOV...
            (rTrg, rObs, ...
            getCompletePointingDirection(dirPointing, SensorParameters.pointingDirBody), ...
            SensorParameters.halfFOV)
        return
    end
    if ~isTargetVisibleToObserver_FOR(rTrg, rObs, dirSun, D_t, SensorParameters)
        return
    end
    bool = 1;
end