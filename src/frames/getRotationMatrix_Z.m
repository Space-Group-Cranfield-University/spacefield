function DCM = getRotationMatrix_Z(theta)
% GETROTATIONMATRIX_Z Rotation matrix for a rotation about the z axis.
%
%   DCM = getRotationMatrix_Z(theta) returns the matrix that rotates a
%   column vector by theta about the z axis (right-hand rule): vRot = DCM * v.
%
%   Inputs:
%     theta - (1,1) rotation angle [rad]
%
%   Outputs:
%     DCM   - (3,3) rotation matrix [-]. Its transpose changes the
%             coordinates of a fixed vector to axes rotated by theta.
%
%   See also getRotationMatrix_X, getRotationMatrix_Y.
    c = cos(theta);
    s = sin(theta);
    DCM = [c -s 0;
        s c 0;
        0 0 1];
end