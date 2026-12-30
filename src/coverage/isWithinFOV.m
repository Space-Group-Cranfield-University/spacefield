function bool = isWithinFOV(rTrg, rObs, dirPointing, halfFOV)
% ISWITHINFOV True if the line of sight is within a cone around a boresight.
%
%   bool = isWithinFOV(rTrg, rObs, dirPointing, halfFOV)
%
%   Inputs:
%     rTrg, rObs  - (3,1) ECI positions [km]
%     dirPointing - (3,1) unit boresight (ECI)
%     halfFOV     - cone half-angle [rad]
%
%   Outputs:
%     bool        - true if the angle to the target is below halfFOV
    dr = rTrg - rObs;
    theta = acos(dr' * dirPointing / norm(dr));
    bool = (theta < halfFOV);
end