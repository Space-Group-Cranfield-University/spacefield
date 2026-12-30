function FOV_eq = getSquareToConicalFOV(FOV)
% GETSQUARETOCONICALFOV Conical FOV with the same solid angle as a square FOV.
%
%   FOV_eq = getSquareToConicalFOV(FOV) returns sqrt(4/pi) FOV
%   (small-angle equality pi (FOV_eq/2)^2 = FOV^2).
%
%   Inputs:
%     FOV    - side of the square field of view [rad]
%
%   Outputs:
%     FOV_eq - full cone angle [rad]
    FOV_eq = sqrt(4/pi) * FOV;
end