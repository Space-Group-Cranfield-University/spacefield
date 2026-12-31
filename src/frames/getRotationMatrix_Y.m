function DCM = getRotationMatrix_Y(theta)
% GETROTATIONMATRIX_Y Rotation matrix for a rotation about the y axis.
%
%   DCM = getRotationMatrix_Y(theta) returns the matrix that rotates a
%   column vector by theta about the y axis (right-hand rule): vRot = DCM * v.
%
%   Inputs:
%     theta - (1,1) rotation angle [rad]
%
%   Outputs:
%     DCM   - (3,3) rotation matrix [-]. Its transpose changes the
%             coordinates of a fixed vector to axes rotated by theta.
%
%   See also getRotationMatrix_X, getRotationMatrix_Z.
    c = cos(theta);
    s = sin(theta);
    DCM = [c 0 s;
        0 1 0;
        -s 0 c];
end