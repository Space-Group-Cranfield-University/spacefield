function flag = isAboveTheHorizon(rObs, rTrg, alpha_e, R)
% ISABOVETHEHORIZON True if the line of sight clears the Earth limb plus a margin.
%
%   flag = isAboveTheHorizon(rObs, rTrg) uses alpha_e = 25 deg, R = 6371 km.
%   flag = isAboveTheHorizon(rObs, rTrg, alpha_e, R)
%
%   The angle between the nadir and the line of sight must exceed the
%   angular radius of the sphere of radius R seen from the observer,
%   asin(R/|rObs|), plus the Earth exclusion angle alpha_e.
%
%   Inputs:
%     rObs    - (3,1) observer ECI position [km]
%     rTrg    - (3,1) target ECI position [km]
%     alpha_e - Earth exclusion angle [rad]
%     R       - Earth radius plus atmosphere height [km]
%
%   Outputs:
%     flag    - true if the target is above the exclusion cone
%
%   Known issues:
%     For |rObs| < R (ground observers when R includes the
%     atmosphere) asin returns a complex angle; check the radar ground
%     networks.
%
%   See also isTargetVisibleToObserver_FOR.
    arguments
        rObs
        rTrg
        alpha_e = deg2rad(25)
        R = initializeAstronomicalConstants().R_E
    end
    rObsNorm = norm(rObs);
    theta_e = asin( R / rObsNorm );
    dr = rObs - rTrg;
    dr_norm = norm(dr);
    target_angle = acos( rObs' * dr / (rObsNorm * dr_norm) );
    relative_visibility = target_angle - theta_e - alpha_e;
    flag = (relative_visibility > 0);

end