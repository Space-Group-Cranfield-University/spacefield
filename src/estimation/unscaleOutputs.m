function [xScaled, P_scaled] = unscaleOutputs(x, P, D)
% UNSCALEOUTPUTS Undo scaleInputs.
%
%   [x, P] = unscaleOutputs(xs, Ps, D) returns D\xs and D\Ps/D' (D
%   defaults to getStandardScaleMatrix).
    arguments
        x
        P
        D = getStandardScaleMatrix
    end
    xScaled = D \ x;
    P_scaled = D \ P / (D');
    %[xScaled, P_scaled] = scaleInputs(x, P, inv(D));
end