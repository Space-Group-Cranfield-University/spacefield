function [xNext, P_next] = stepUKF(deltaT, xPrev, P_prev, y, f, h, R, isScaled, D)
% STEPUKF One unscented Kalman filter step.
%
%   [xNext, Pnext] = stepUKF(deltaT, x, P, y, f, h, R) predicts (x, P) with
%   f over deltaT and updates with the measurement y, the measurement
%   function h and the measurement noise covariance R. The state is scaled
%   internally (getStandardScaleMatrix); measurements are not.
%   [...] = stepUKF(..., R, isScaled, D) sets the scaling.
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
    yPred = Y_pred * wMeanVec;
    Y_var = Y_pred - yPred;
    Pyy = Y_var * diag(wCovVec) * Y_var';
    Pyy = Pyy + R;            % measurement noise (measurement units, not scaled)
    Pyy = 0.5*(Pyy + Pyy');   % symmetry fix, guarantees long-term stability of positive definiteness
    Pyy = Pyy + filterParameters.jitter*eye(size(Pyy, 1)); % Diagonal jitter is added to prevent the matrix from becoming singular
    Pxy = X_var * diag(wCovVec) * Y_var';
    L = chol(Pyy,'lower'); % Helps numerical robustness
    K = (Pxy / L') / L;
    xNext = xPred + K * (y - yPred);
    P_next = P_pred - K * Pyy * K';
    P_next = ( P_next + P_next' ) / 2; % Helps positive definitness
    % unscale everything at the end
    [xNext, P_next] = unscaleOutputs(xNext, P_next, D);
end