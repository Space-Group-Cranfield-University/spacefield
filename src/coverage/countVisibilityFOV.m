function nVisible = countVisibilityFOV(rTrg, rObsMat, dirPointingMat, dirSun, D_t, SensorParameters)
% COUNTVISIBILITYFOV Number of observers whose field of view contains a target.
%
%   nVisible = countVisibilityFOV(rTrg, rObsMat, dirPointingMat, dirSun, D_t)
%   nVisible = countVisibilityFOV(..., SensorParameters)
%
%   Inputs:
%     rTrg             - (3,1) target ECI position [km]
%     rObsMat          - (S,3) observer ECI positions [km]
%     dirPointingMat   - (S,3) unit pointing directions (ECI)
%     dirSun           - (3,1) unit Sun direction (ECI)
%     D_t              - target size [m]
%     SensorParameters - struct (getReducedSensorParameters)
%
%   Outputs:
%     nVisible         - number of observers that see the target
%
%   History:
%     2026-12-30: the function failed whenever an observer was tested
%     (extra R_H argument to isTargetVisibleToObserver_FOV, undefined
%     counter). R_H is now taken from SensorParameters.R_H.
%
%   See also isTargetVisibleToObserver_FOV, countVisibilityFOR.
    arguments
        rTrg
        rObsMat
        dirPointingMat
        dirSun
        D_t
        SensorParameters = getReducedSensorParameters
    end
    nVisible = 0;
    for k = 1:size(rObsMat, 1)
        rObs = rObsMat(k, :)';
        dirPointing = dirPointingMat(k, :)';
        if isTargetVisibleToObserver_FOV(rTrg, rObs, dirPointing, dirSun, D_t, SensorParameters)
            nVisible = nVisible + 1;
        end
    end
end