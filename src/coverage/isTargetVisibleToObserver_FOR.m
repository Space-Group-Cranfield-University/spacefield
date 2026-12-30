function bool = isTargetVisibleToObserver_FOR(rTrg, rObs, dirSun, D_t, SensorParameters)
% ISTARGETVISIBLETOOBSERVER_FOR True if a target is in an observer's field of regard.
%
%   bool = isTargetVisibleToObserver_FOR(rTrg, rObs, dirSun, D_t)
%   bool = isTargetVisibleToObserver_FOR(..., SensorParameters)
%
%   Visible if (optical only) the target is not eclipsed, the line of sight
%   clears the Earth limb plus alpha_e, (optical only) it is outside the Sun
%   exclusion cone alpha_s, and the signal is strong enough
%   (isScatteringWeak). R_H is the Earth radius plus atmosphere.
%
%   Inputs:
%     rTrg, rObs       - (3,1) ECI positions [km]
%     dirSun           - (3,1) unit Sun direction (ECI)
%     D_t              - target size [m]
%     SensorParameters - struct with sensorType, R_H, alpha_e, alpha_s and
%                        V_lim (or radar fields)
%
%   Outputs:
%     bool             - 1 if visible
%
%   See also isEclipsed, isAboveTheHorizon, isSunExcluded, isScatteringWeak.
    arguments
        rTrg
        rObs
        dirSun
        D_t
        SensorParameters = getReducedSensorParameters()
    end
    bool = 0;
    if SensorParameters.sensorType == "optical" && isEclipsed(rTrg, dirSun, SensorParameters.R_H)
        return
    end
    if ~isAboveTheHorizon(rObs, rTrg, SensorParameters.alpha_e, SensorParameters.R_H)
        return
    end
    if SensorParameters.sensorType == "optical" && ~isSunExcluded(rObs, rTrg, dirSun, SensorParameters.alpha_s)
        return
    end
    if isScatteringWeak(rObs, rTrg, dirSun, D_t, SensorParameters)
        return
    end
    bool = 1;
end