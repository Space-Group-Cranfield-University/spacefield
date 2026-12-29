function DCM = getRotationMatrixLVLHToECI(x)
% GETROTATIONMATRIXLVLHTOECI Rotation matrix from the LVLH frame to ECI.
%
%   DCM = getRotationMatrixLVLHToECI(x) returns the 3x3 matrix whose columns
%   are the LVLH unit vectors expressed in ECI: v_ECI = DCM * v_LVLH.
%
%   Inputs:
%     x   - (6,1) ECI state [r; v] [km, km/s] (only directions matter)
%
%   Outputs:
%     DCM - (3,3) rotation matrix LVLH -> ECI [-]. Columns:
%           e_x radial (along r), e_y = e_z x e_x (along-track, prograde
%           for circular orbits), e_z orbit normal (along r x v).
%
%   Assumptions:
%     x must be a column vector; r and v must not be parallel.
%
%   See also getRotationMatrixLocalToECI, getRotationMatrixLocalToLVLH.
    r = x(1:3);
    v = x(4:6);
    h = cross(r, v);
    e_x = r / norm(r);
    e_z = h / norm(h);
    e_y = cross(e_z, e_x);
    DCM = [e_x, e_y, e_z];
end
