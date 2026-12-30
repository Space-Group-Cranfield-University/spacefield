function [meanEstimationErrorUnderTracking, meanEstimationErrorUnderTrackingVec, ...
        medianEstimationErrorUnderTracking, medianEstimationErrorUnderTrackingVec] = ...
        computeEstimationErrorUnderTracking...
        (estimationErrorMat, targetVisibilityMat, nFold)
% COMPUTEESTIMATIONERRORUNDERTRACKING Errors of targets while they are observed.
%
%   [meanAll, meanVec, medianAll, medianVec] = computeEstimationErrorUnderTracking(errMat, visMat)
%   keeps the errors of (target, step) pairs observed by at least one
%   sensor and returns their mean and median per step and over the run.
%   [...] = computeEstimationErrorUnderTracking(errMat, visMat, nFold)
%   requires at least nFold observers.
%
%   Inputs:
%     errMat - (M,N) estimation errors [km]
%     visMat - (M,N) number of observers seeing each target
%
%   Notes:
%     Zero errors are treated as "not observed" (filtered by EE > 0).
    arguments
        estimationErrorMat
        targetVisibilityMat
        nFold = 1
    end
    targetVisibilityMat = (targetVisibilityMat >= nFold);
    estimationErrorMat = estimationErrorMat .* targetVisibilityMat;
    EE_list = [];
    for j =1:size(estimationErrorMat, 2)
        EE_vec = [];
        for k = 1:size(estimationErrorMat, 1)
            EE = estimationErrorMat(k, j);
            if EE > 0
                EE_vec = [EE_vec, EE];
            end
        end
        meanEstimationErrorUnderTrackingVec(j) = mean(EE_vec);
        medianEstimationErrorUnderTrackingVec(j) = median(EE_vec);
        if ~isempty(EE_vec)
            EE_list = [EE_list, EE_vec];
        end
    end
    meanEstimationErrorUnderTracking = mean(EE_list);
    medianEstimationErrorUnderTracking = median(EE_list);
end