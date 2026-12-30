function D = getStandardScaleMatrix()
% GETSTANDARDSCALEMATRIX State scaling used inside the UKF.
%
%   D = getStandardScaleMatrix() returns diag(1/7500 [1/km] x3, 1/7.5
%   [s/km] x3), which brings LEO positions and velocities close to 1.
    D = blkdiag(eye(3)*(1/7500), eye(3)*(1/7.5));
end