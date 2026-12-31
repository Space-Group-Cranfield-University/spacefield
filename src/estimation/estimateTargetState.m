function TRG = estimateTargetState(deltaT, timestep, kTarget, TRG, y, h, R, isAngle)
% ESTIMATETARGETSTATE One UKF step (or prediction only) for one target.
%
%   TRG = estimateTargetState(deltaT, timestep, k, TRG, y, h, R, isAngle) predicts
%   the state of target k from timestep-1 with two-body and J2 gravity
%   (stepJ2) and, when y is not empty, updates it with the
%   measurement y, the measurement function h and the noise covariance R.
%   isAngle marks the elements of y that are angles (default none, see
%   stepUKF).
%
%   History:
%     Until 2026-12-31 the prediction used two-body motion only. For targets
%     that move with J2 the filter was then overconfident and ignored most
%     of the information in the measurements.
%
%   See also stepUKF, predictUT, updateAllTargetStates.
    if nargin < 8
        isAngle = false(size(y));
    end
    CONST = initializeAstronomicalConstants();
    f = @(x) stepJ2(x, deltaT, CONST);
    xPrev = TRG(kTarget).xMatEst(timestep - 1, :)';
    P_prev = TRG(kTarget).P(:, :, timestep - 1);
    if ~isempty(y)
        [xNext, P_next] = stepUKF(deltaT, xPrev, P_prev, y, f, h, R, 1, getStandardScaleMatrix, isAngle);
    else
        [xNext, P_next] = predictUT(deltaT, xPrev, P_prev, f);
    end
    TRG(kTarget).xMatEst(timestep, :) = xNext';
    TRG(kTarget).P(:, :, timestep) = P_next;
end