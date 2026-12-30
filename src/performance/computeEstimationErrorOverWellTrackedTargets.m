function [meanWellTrackedEstimationError, meanWellTrackedEstimationErrorVec] = ...
    computeEstimationErrorOverWellTrackedTargets(estimationErrorMat, isWellTrackedMat)
% COMPUTEESTIMATIONERROROVERWELLTRACKEDTARGETS Mean error over well-tracked targets.
%
%   [m, mVec] = computeEstimationErrorOverWellTrackedTargets(errMat, isWellTrackedMat)
%   returns per step the mean estimation error over the targets marked
%   well tracked (NaN when none), and the mean over all well-tracked
%   (target, step) pairs (until 2026-12-30 always 0).
    meanWellTrackedEstimationErrorVec = nan(1, size(isWellTrackedMat, 2));
    meanWellTrackedEstimationError = mean(estimationErrorMat(isWellTrackedMat > 0));
    for j = 1:size(isWellTrackedMat, 2)
        %meanWellTrackedEstimationErrorVec(j) = 0;
        nWellTrackedTargets = 0;
        for k = 1:size(isWellTrackedMat, 1)
            if isWellTrackedMat(k, j)
                if isnan(meanWellTrackedEstimationErrorVec(j))
                    meanWellTrackedEstimationErrorVec(j) = ...
                        estimationErrorMat(k, j);
                    nWellTrackedTargets = 1;
                else
                    nWellTrackedTargets = nWellTrackedTargets + 1;
                    meanWellTrackedEstimationErrorVec(j) = ...
                        ( (nWellTrackedTargets - 1) * ...
                        meanWellTrackedEstimationErrorVec(j) + ...
                        estimationErrorMat(k, j) ) / nWellTrackedTargets;
                end
            end
        end
    end
end