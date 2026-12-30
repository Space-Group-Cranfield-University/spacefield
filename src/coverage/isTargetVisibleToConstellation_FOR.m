function bool = isTargetVisibleToConstellation_FOR(rTrg, rObsMat, dirSun, D_t, nFold, SensorParameters)
% ISTARGETVISIBLETOCONSTELLATION_FOR True if at least nFold observers see a target (field of regard).
%
%   bool = isTargetVisibleToConstellation_FOR(rTrg, rObsMat, dirSun, D_t)
%   bool = isTargetVisibleToConstellation_FOR(..., nFold, SensorParameters)
%
%   Inputs:
%     rTrg             - (3,1) target ECI position [km]
%     rObsMat          - (S,3) observer ECI positions [km]
%     dirSun           - (3,1) unit Sun direction (ECI)
%     D_t              - target size [m]
%     nFold            - observers needed, default 1
%     SensorParameters - struct (getReducedSensorParameters)
%
%   Outputs:
%     bool             - 1 if at least nFold observers see the target
%
%   See also isTargetVisibleToObserver_FOR, estimateGeometricCoverage.
    arguments
        rTrg
        rObsMat
        dirSun
        D_t
        nFold = 1
        SensorParameters = getReducedSensorParameters
    end
    bool = 0;
    nVisible = 0;
    for k = 1:size(rObsMat, 1)
        rObs = rObsMat(k, :)';
        if isTargetVisibleToObserver_FOR(rTrg, rObs, dirSun, D_t, SensorParameters)
            nVisible = nVisible + 1;
        end
        if nVisible == nFold
            bool = 1;
            break
        end
    end
end