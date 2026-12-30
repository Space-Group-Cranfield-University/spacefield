function [nTrackedTargets, nTrackedTargetsVec] = computeNumberOfTargetsTrackedOnce(targetVisibilityMat, nMeasurements)
% COMPUTENUMBEROFTARGETSTRACKEDONCE Targets observed at least once so far.
%
%   [n, nVec] = computeNumberOfTargetsTrackedOnce(visMat) returns, for each
%   step, the number of targets observed at least once up to that step
%   (nVec), and its mean over the steps (n).
%   [...] = computeNumberOfTargetsTrackedOnce(visMat, nMeasurements)
%   requires at least nMeasurements simultaneous observers.
%
%   Notes:
%     n depends on the run length (mean of a growing curve).
    arguments
        targetVisibilityMat
        nMeasurements = 1
    end
    seenSoFar = cummax(double(targetVisibilityMat >= nMeasurements), 2);
    nTrackedTargetsVec = sum(seenSoFar, 1);
    nTrackedTargets = mean(nTrackedTargetsVec);
end

function nTrackedTargets = countTrackedTargets(targetVisibilityMat, nMeasurements)
    targetVisibilityMat = (targetVisibilityMat >= nMeasurements);
    targetVisibilityVec = sum(targetVisibilityMat, 2);
    targetVisibilityVec = (targetVisibilityVec >= 1);
    nTrackedTargets = sum(targetVisibilityVec);
end