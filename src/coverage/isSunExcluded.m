function bool = isSunExcluded(rObs, rTrg, dirSun, alpha_s)
% ISSUNEXCLUDED True if the line of sight is outside the Sun exclusion cone.
%
%   bool = isSunExcluded(rObs, rTrg, dirSun) uses alpha_s = 25 deg.
%   bool = isSunExcluded(rObs, rTrg, dirSun, alpha_s)
%
%   Returns true (no blinding) if the observer is in eclipse (isEclipsed
%   with its default R = 6471 km) or if the angle between the line of sight
%   and the Sun direction exceeds alpha_s.
%
%   Inputs:
%     rObs, rTrg - (3,1) ECI positions [km]
%     dirSun     - (3,1) unit Sun direction (ECI)
%     alpha_s    - Sun exclusion angle [rad]
%
%   Outputs:
%     bool       - true if the Sun does not blind the sensor
%
%   See also isEclipsed, isTargetVisibleToObserver_FOR.
    arguments
        rObs
        rTrg
        dirSun
        alpha_s = deg2rad(25)
    end
    bool = 1;
    if isEclipsed(rObs, dirSun)
        return
    end
    dr = rTrg - rObs;
    drNorm = norm(dr);
    targetAngle = acos( dr'*dirSun / drNorm );
    sunExclusionDifference = targetAngle - alpha_s;
    bool = (sunExclusionDifference > 0);
end