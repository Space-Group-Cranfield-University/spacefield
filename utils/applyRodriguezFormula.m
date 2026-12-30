function r_2 = applyRodriguezFormula(r_1, h, theta)
% APPLYRODRIGUEZFORMULA Rotate a vector about a unit axis (Rodrigues' formula).
%
%   r_2 = applyRodriguezFormula(r_1, h, theta) rotates r_1 by theta [rad]
%   about the unit vector h (right-hand rule).
%
%   Inputs:
%     r_1   - (3,1) vector
%     h     - (3,1) unit rotation axis (not normalised here)
%     theta - rotation angle [rad]
%
%   Reference:
%     https://en.wikipedia.org/wiki/Rodrigues%27_rotation_formula
    r_2 = r_1 * cos(theta) + cross(h, r_1) * sin(theta) + h * (h' * r_1) * (1 - cos(theta));
end