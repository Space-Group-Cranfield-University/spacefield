function [xNext, P_next] = stepUKF(deltaT, xPrev, P_prev, y, f, h, R, isScaled, D, isAngle)
% STEPUKF One unscented Kalman filter step.
%
%   [xNext, Pnext] = stepUKF(deltaT, x, P, y, f, h, R) predicts (x, P) with
%   f over deltaT and updates with the measurement y, the measurement
%   function h and the measurement noise covariance R. The state is scaled
%   internally (getStandardScaleMatrix); measurements are not.
%   [...] = stepUKF(..., R, isScaled, D) sets the scaling.
%   [...] = stepUKF(..., R, isScaled, D, isAngle) marks the elements of y
%   that are angles [rad]: their differences are wrapped to [-pi, pi), so
%   that a target crossing azimuth 180 deg gives no 360 deg innovation.
%
%   History:
%     Until 2026-12-30 there was no R input: Pyy held only the spread of the
%     predicted measurements plus a 1e-12 jitter, so measurements were
%     treated as nearly exact.
    arguments
        deltaT
        xPrev
        P_prev
        y
        f
        h
        R
        isScaled = 1
        D = getStandardScaleMatrix
        isAngle = false(size(y))
    end
    if ~isScaled
        D = eye(numel(xPrev));
    end
    % Scale inputs to be close to 1.0
    [xPrev, P_prev] = scaleInputs(xPrev, P_prev, D);
    % Compute sigma points on scaled inputs
    [wMeanVec, wCovVec, filterParameters] = getWeightsUKF(size(xPrev, 1));
    [xPred, P_pred, X_pred, X_var] = ...
        predictUT(deltaT, xPrev, P_prev, f, wMeanVec, wCovVec, filterParameters, isScaled, D, 1);
    Y_pred = [];
    % Measurements are taken from unscaled states
    for k = 1:size(X_pred, 2)
        Y_pred = [Y_pred, h(D \ X_pred(:, k))];
    end
    Y_pred(isAngle, :) = Y_pred(isAngle, 1) + wrapAngle(Y_pred(isAngle, :) - Y_pred(isAngle, 1));
    yPred = Y_pred * wMeanVec;
    Y_var = Y_pred - yPred;
    Pyy = Y_var * diag(wCovVec) * Y_var';
    Pyy = Pyy + R;            % measurement noise (measurement units, not scaled)
    Pyy = 0.5*(Pyy + Pyy');   % symmetry fix, guarantees long-term stability of positive definiteness
    Pyy = Pyy + filterParameters.jitter*eye(size(Pyy, 1)); % Diagonal jitter is added to prevent the matrix from becoming singular
    Pxy = X_var * diag(wCovVec) * Y_var';
    L = chol(Pyy,'lower'); % Helps numerical robustness
    K = (Pxy / L') / L;
    innovation = y - yPred;
    innovation(isAngle) = wrapAngle(innovation(isAngle));
    xNext = xPred + K * innovation;
    P_next = P_pred - K * Pyy * K';
    P_next = ( P_next + P_next' ) / 2; % Helps positive definitness
    % unscale everything at the end
    [xNext, P_next] = unscaleOutputs(xNext, P_next, D);
end

function angle = wrapAngle(angle)
% Angle in [-pi, pi).
    angle = mod(angle + pi, 2*pi) - pi;
end
