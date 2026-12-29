function DCM = getRotationMatrixLocalToLVLH()
% GETROTATIONMATRIXLOCALTOLVLH Rotation matrix from the sensor local frame to LVLH.
%
%   DCM = getRotationMatrixLocalToLVLH() returns the constant 3x3 matrix
%   with v_LVLH = DCM * v_Local.
%
%   Outputs:
%     DCM - (3,3) rotation matrix Local -> LVLH [-]. The local axes map as
%           x_Local -> +z_LVLH (orbit normal), y_Local -> +y_LVLH
%           (along-track), z_Local -> -x_LVLH (nadir, the default
%           boresight).
%
%   See also getRotationMatrixLocalToECI, getRotationMatrixLVLHToECI.
    DCM = [0 0 -1; 0 1 0; 1 0 0];
end
