function DCM = getRotationMatrix_X(theta)
% GETROTATIONMATRIX_X Rotation matrix for a rotation about the x axis.
%
%   DCM = getRotationMatrix_X(theta) returns the matrix that rotates a
%   column vector by theta about the x axis (right-hand rule): vRot = DCM * v.
%
%   Inputs:
%     theta - (1,1) rotation angle [rad]
%
%   Outputs:
%     DCM   - (3,3) rotation matrix [-]. Its transpose changes the
%             coordinates of a fixed vector to axes rotated by theta.
%
%   See also getRotationMatrix_Y, getRotationMatrix_Z.
    c = cos(theta);
    s = sin(theta);
    DCM = [1 0 0;
        0 c -s;
        0 s c];
end