function [xPred, P_pred, X_pred, X_var] = ...
        predictUT(deltaT, xPrev, P_prev, f, wMeanVec, wCovVec, filterParameters, isScaled, D, calledWithinFilter)
% PREDICTUT Unscented prediction of mean and covariance.
%
%   [xPred, Ppred] = predictUT(deltaT, x, P, f) propagates the sigma points
%   of (x, P) through f, in scaled coordinates (getStandardScaleMatrix),
%   and adds the process noise getProcessNoiseCovariance(deltaT).
%   [xPred, Ppred, Xpred, Xvar] = predictUT(deltaT, x, P, f, wMean, wCov, p, isScaled, D, calledWithinFilter)
%   is the form used by stepUKF (inputs already scaled).
%
%   History:
%     Until 2026-12-30 Q was added unscaled to the scaled covariance, i.e.
%     multiplied by about 7500^2 in position.
    arguments
        deltaT
        xPrev
        P_prev
        f
        wMeanVec = []
        wCovVec = []
        filterParameters = []
        isScaled = 1
        D = getStandardScaleMatrix
        calledWithinFilter = 0
    end
    if isempty(wMeanVec)
        [wMeanVec, wCovVec, filterParameters] = getWeightsUKF(size(xPrev, 1));
    elseif isempty(wCovVec) || isempty(filterParameters)
        error("spacefield:estimation:incompleteWeights", ...
            "Give wMeanVec, wCovVec and filterParameters together (see getWeightsUKF).");
    end
    if ~isScaled
        D = eye(numel(xPrev));
    end
    if ~calledWithinFilter
        [xPrev, P_prev] = scaleInputs(xPrev, P_prev, D);
    end
    X = getSigmaPointsUKF(xPrev, P_prev, filterParameters);
    X_pred = [];
    for k = 1:size(X, 2)
        X_pred = [X_pred, D*f(D \ X(:, k))];
    end
    xPred = X_pred * wMeanVec;
    X_var = X_pred - xPred;
    Q = getProcessNoiseCovariance(deltaT);
    P_pred = X_var * diag(wCovVec) * X_var' + D * Q * D';  % Q in scaled coordinates
    if ~calledWithinFilter
        [xPred, P_pred] = unscaleOutputs(xPred, P_pred, D);
    end
    P_pred = (P_pred + P_pred') / 2; % Helps positive definitness
end