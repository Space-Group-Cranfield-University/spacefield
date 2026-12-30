function METRICS = computeSimulationMetrics(HISTORY, minTrackLength)
% COMPUTESIMULATIONMETRICS Tracks, completeness and estimation errors of a run.
%
%   METRICS = computeSimulationMetrics(HISTORY) computes every metric from
%   the output of simulateNetwork, without changing it, so metrics can be
%   recomputed from saved runs.
%   METRICS = computeSimulationMetrics(HISTORY, minTrackLength) sets the
%   shortest track [s] that makes a target well tracked, default
%   getStandardSimulationOptions().minTrackLength.
%
%   Outputs:
%     METRICS - struct with
%       tracks             {1,M} (K,2) [first, last] step of every track
%       nTrackVec          (1,M) tracks per target
%       allTrackLengths, allTbts      track lengths and gaps [s]
%       nTrackedTargets, nTrackedTargetsVec
%                          see computeNumberOfTargetsTrackedOnce
%       nWellTracked, nWellTrackedVec, isWellTrackedMat
%                          see computeNumberOfWellTrackedTargets
%       completeness       see computeCompleteness
%     and, if HISTORY holds estimates,
%       estimationErrorMat (M,N) position errors [km]
%       normalizedEstimationErrorVec (1,N) mean normalised error squared
%       mean/medianEstimationErrorUnderTracking(Vec)
%                          see computeEstimationErrorUnderTracking
%
%   See also simulateNetwork, fullDynamicSimulation.
    arguments
        HISTORY (1,1) struct
        minTrackLength (1,1) double = getStandardSimulationOptions().minTrackLength
    end
    deltaT = HISTORY.timeVec(2) - HISTORY.timeVec(1);
    visibility = HISTORY.targetVisibilityMat;
    [Targets, ~, ~, ~, METRICS.nTrackVec, ~, ~, METRICS.allTrackLengths, METRICS.allTbts] = ...
        computeTrackQualityMetrics(HISTORY.Targets, visibility, deltaT);
    METRICS.tracks = {Targets.track};
    [METRICS.nTrackedTargets, METRICS.nTrackedTargetsVec] = computeNumberOfTargetsTrackedOnce(visibility);
    [~, METRICS.nWellTracked, METRICS.nWellTrackedVec, METRICS.isWellTrackedMat] = ...
        computeNumberOfWellTrackedTargets(HISTORY.Targets, visibility, ...
        HISTORY.bestAvailableSensor, deltaT, minTrackLength);
    METRICS.completeness = computeCompleteness(visibility);

    if isfield(HISTORY.Targets, "positionErrorMat")
        [METRICS.estimationErrorMat, METRICS.normalizedEstimationErrorVec] = ...
            computePositionErrors(HISTORY.Targets, size(visibility, 2));
        [METRICS.meanEstimationErrorUnderTracking, METRICS.meanEstimationErrorUnderTrackingVec, ...
            METRICS.medianEstimationErrorUnderTracking, METRICS.medianEstimationErrorUnderTrackingVec] = ...
            computeEstimationErrorUnderTracking(METRICS.estimationErrorMat, visibility);
    end
end

function [errorMat, normalizedErrorVec] = computePositionErrors(Targets, nSteps)
% Position error norms (M,N) and mean normalised error squared (1,N).
    errorMat = zeros(size(Targets, 2), nSteps);
    normalizedErrorVec = zeros(1, nSteps);
    for j = 1:nSteps
        for k = 1:size(Targets, 2)
            e = Targets(k).positionErrorMat(j, :);
            errorMat(k, j) = norm(e);
            normalizedErrorVec(j) = normalizedErrorVec(j) + e * (Targets(k).P(1:3, 1:3, j) \ e');
        end
    end
    normalizedErrorVec = normalizedErrorVec / size(Targets, 2);
end
