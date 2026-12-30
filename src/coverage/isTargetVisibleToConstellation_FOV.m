function bool = isTargetVisibleToConstellation_FOV(rTrg, rObsMat, dirPointingMat, dirSun, D_t, nFold, SensorParameters)
% ISTARGETVISIBLETOCONSTELLATION_FOV True if at least nFold observers see a target (field of view).
%
%   bool = isTargetVisibleToConstellation_FOV(rTrg, rObsMat, dirPointingMat, dirSun, D_t)
%   bool = isTargetVisibleToConstellation_FOV(..., nFold, SensorParameters)
%
%   Inputs:
%     rTrg             - (3,1) target ECI position [km]
%     rObsMat          - (S,3) observer ECI positions [km]
%     dirPointingMat   - (S,3) unit pointing directions (ECI)
%     dirSun           - (3,1) unit Sun direction (ECI)
%     D_t              - target size [m]
%     nFold            - observers needed, default 1
%     SensorParameters - struct (getReducedSensorParameters)
%
%   Outputs:
%     bool             - 1 if at least nFold observers see the target
%
%   History:
%     2026-12-30: the R_H argument was removed; it was passed on to
%     isTargetVisibleToObserver_FOV, which does not accept it, so every
%     call failed. R_H comes from SensorParameters.R_H.
%
%   See also isTargetVisibleToObserver_FOV.
    arguments
        rTrg
        rObsMat
        dirPointingMat
        dirSun
        D_t
        nFold = 1
        SensorParameters = getReducedSensorParameters
    end
    bool = 0;
    nVisible = 0;
    for k = 1:size(rObsMat, 1)
        rObs = rObsMat(k, :)';
        dirPointing = dirPointingMat(k, :)';
        if isTargetVisibleToObserver_FOV(rTrg, rObs, dirPointing, dirSun, D_t, SensorParameters)
            nVisible = nVisible + 1;
        end
        if nVisible == nFold
            bool = 1;
            break
        end
    end
end