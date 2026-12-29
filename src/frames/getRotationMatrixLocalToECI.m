function DCM = getRotationMatrixLocalToECI(x)
% GETROTATIONMATRIXLOCALTOECI Rotation matrix from the sensor local frame to ECI.
%
%   DCM = getRotationMatrixLocalToECI(x) returns the 3x3 matrix with
%   v_ECI = DCM * v_Local, composed as LVLH->ECI times Local->LVLH.
%
%   Inputs:
%     x   - (6,1) ECI state of the observer [r; v] [km, km/s]
%
%   Outputs:
%     DCM - (3,3) rotation matrix Local -> ECI [-]
%
%   See also getRotationMatrixLocalToLVLH, getRotationMatrixLVLHToECI.
    DCM_LocalToLVLH = getRotationMatrixLocalToLVLH;
    DCM_LVLHToECI = getRotationMatrixLVLHToECI(x);
    DCM = DCM_LVLHToECI * DCM_LocalToLVLH;
end
