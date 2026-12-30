function TRG = estimateTargetState(deltaT, timestep, kTarget, TRG, y, h)
% ESTIMATETARGETSTATE One UKF step (or prediction only) for one target.
%
%   TRG = estimateTargetState(deltaT, timestep, k, TRG, y, h) predicts the
%   state of target k from timestep-1 with two-body dynamics
%   (stepKeplerian) and, when y is not empty, updates it with the
%   measurement y and the measurement function h.
%
%   Known issues:
%     The measurement noise covariance is not passed to the filter.
%
%   See also stepUKF, predictUT, updateAllTargetStates.
    f = @(x) stepKeplerian(x, deltaT);
    xPrev = TRG(kTarget).xMatEst(timestep - 1, :)';
    P_prev = TRG(kTarget).P(:, :, timestep - 1);
    if ~isempty(y)
        [xNext, P_next] = stepUKF(deltaT, xPrev, P_prev, y, f, h);
    else
        [xNext, P_next] = predictUT(deltaT, xPrev, P_prev, f);
    end
    TRG(kTarget).xMatEst(timestep, :) = xNext';
    TRG(kTarget).P(:, :, timestep) = P_next;
end