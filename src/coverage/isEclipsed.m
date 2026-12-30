function flag = isEclipsed(rTrg, dirSun, R)
% ISECLIPSED True if a point is in the Earth's cylindrical shadow.
%
%   flag = isEclipsed(rTrg, dirSun) uses R = 6471 km.
%   flag = isEclipsed(rTrg, dirSun, R)
%
%   Inputs:
%     rTrg   - (3,1) ECI position [km]
%     dirSun - (3,1) unit Sun direction (ECI)
%     R      - Earth radius plus atmosphere height [km]
%
%   Outputs:
%     flag   - true if behind the terminator plane and inside the shadow
%              cylinder of radius R
%
%   See also isSunExcluded, isTargetVisibleToObserver_FOR.
    arguments
        rTrg
        dirSun
        R = initializeAstronomicalConstants().R_E + 100
    end
    % positive if the target is behind the plane of the terminator
    eclipse_behind_earth = rTrg' * dirSun;

    % positive if the target is within the cylinder tangent to the Earth 
    % at the terminator
    eclipse_within_earth = (rTrg' * dirSun)^2 - norm(rTrg)^2 + R^2;

    flag = (eclipse_behind_earth < 0) && (eclipse_within_earth > 0);

end