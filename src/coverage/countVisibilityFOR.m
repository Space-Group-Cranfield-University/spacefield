function nVisible = countVisibilityFOR(rTrg, rObsMat, dirSun, D_t, SensorParameters)
% COUNTVISIBILITYFOR Number of observers whose field of regard contains a target.
%
%   nVisible = countVisibilityFOR(rTrg, rObsMat, dirSun, D_t)
%   nVisible = countVisibilityFOR(rTrg, rObsMat, dirSun, D_t, SensorParameters)
%
%   Inputs:
%     rTrg             - (3,1) target ECI position [km]
%     rObsMat          - (S,3) observer ECI positions [km]
%     dirSun           - (3,1) unit Sun direction (ECI)
%     D_t              - target size [m]
%     SensorParameters - struct (getReducedSensorParameters), same for all
%
%   Outputs:
%     nVisible         - number of observers that see the target
%
%   See also isTargetVisibleToObserver_FOR, getVisibilityGrid.
    arguments
        rTrg
        rObsMat
        dirSun
        D_t
        SensorParameters = getReducedSensorParameters
    end
    nVisible = 0;
    for k = 1:size(rObsMat, 1)
        rObs = rObsMat(k, :)';
        if isTargetVisibleToObserver_FOR(rTrg, rObs, dirSun, D_t, SensorParameters)
            nVisible = nVisible + 1;
        end
    end
end