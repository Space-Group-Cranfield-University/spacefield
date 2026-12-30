function [xScaled, P_scaled] = scaleInputs(x, P, D)
% SCALEINPUTS Scale a state and its covariance.
%
%   [xs, Ps] = scaleInputs(x, P, D) returns D*x and D*P*D' (D defaults to
%   getStandardScaleMatrix).
    arguments
        x
        P
        D = getStandardScaleMatrix
    end
    xScaled = D * x;
    P_scaled = D * P * D';
end