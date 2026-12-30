function [estimationError, estimationErrorMat, traceError,...
    normalizedEstimationError] = computeEstimationError(timeVec, TRG)
% COMPUTEESTIMATIONERROR Position estimation errors of the filtered targets.
%
%   [meanErr, errMat, meanSqrtTrace, meanNEES] = computeEstimationError(timeVec, TRG)
%   returns, per step, the mean position error over targets, the error of
%   each target, the mean sqrt(trace) of the position covariance and the
%   mean normalised estimation error squared (position only).
%
%   Inputs:
%     TRG - (1,M) targets with .xMat, .xMatEst (N,6) [km, km/s] and .P (6,6,N)
%
%   Outputs:
%     meanErr       - (1,N) [km]
%     errMat        - (M,N) [km]
%     meanSqrtTrace - (1,N) [km]
%     meanNEES      - (1,N) [-]
    estimationError = zeros(size(timeVec));
    traceError = zeros(size(timeVec));
    normalizedEstimationError = zeros(size(timeVec));
    for j = 1:size(timeVec, 2)
        estimationError(j) = 0;
        traceError(j) = 0;
        normalizedEstimationError(j) = 0;
        for k = 1:size(TRG, 2)
            EE = TRG(k).xMatEst(j, 1:3) - TRG(k).xMat(j, 1:3);
            P = TRG(k).P(1:3,1:3,j);
            estimationErrorMat(k, j) = norm(EE);
            estimationError(j) = estimationError(j) + norm(EE);
            traceError(j) = traceError(j) + sqrt(trace(P));
            normalizedEstimationError(j) = normalizedEstimationError(j) + ...
                EE * ( P \ EE') ;
        end
        estimationError(j) = estimationError(j) / size(TRG, 2);
        traceError(j) = traceError(j) / size(TRG, 2);
        normalizedEstimationError(j) = normalizedEstimationError(j) / size(TRG, 2);
    end
end