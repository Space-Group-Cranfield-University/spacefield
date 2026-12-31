function [nObservedTargets, nWeightedTargets, taggedTargets, targetWeights] = ...
                countTaskingVisibilityOverTargetPopulation...
                (timestep, OBS, TRG, prevObsTrgCrossVisibilityVec, dirSun, ...
                OPTIONS, rTrgMat)
% COUNTTASKINGVISIBILITYOVERTARGETPOPULATION Score one pointing of one sensor.
%
%   [nObserved, nWeighted, tagged, weights] = countTaskingVisibilityOverTargetPopulation(
%       timestep, OBS, TRG, prevVisibilityVec, dirSun, OPTIONS)
%   counts the targets visible with the observer's pointing at `timestep`.
%   Targets seen at the previous step are weighted by
%   OPTIONS.valueOfPreviouslyObserved. With OPTIONS.isTargetStateUncertain,
%   optical sensors see target positions perturbed by Gaussian noise of
%   OPTIONS.positionError [km] per axis.
%   [...] = countTaskingVisibilityOverTargetPopulation(..., OPTIONS, rTrgMat)
%   uses the given true target positions instead of reading them from TRG
%   (faster when many pointings are scored at the same step).
%
%   Inputs:
%     timestep          - (1,1) time-step index
%     OBS               - (1,1) observer (one sensor only)
%     TRG               - (1,M) targets with .xMat and .D_t
%     prevVisibilityVec - (1,M) visibility of this observer at the previous step
%     dirSun            - (3,1) unit Sun direction in ECI
%     OPTIONS           - greedy options (getStandardGreedyOptions)
%     rTrgMat           - (M,3) target ECI positions at `timestep` [km],
%                         optional (getTargetPositionMatrix)
%
%   Outputs:
%     nObserved - number of visible targets
%     nWeighted - weighted number of visible targets
%     tagged    - indices of the visible targets
%     weights   - their weights
%
%   Notes:
%     Optical targets closer than positionError * FOV (about 1 km)
%     are skipped when target states are uncertain.
%
%   History:
%     Until 2026-12-30 the one-sensor check used k before the target loop
%     defined it (every call errored), and the 1 km rule
%     compared the geocentric target distance, so it never applied.
%     2026-12-30: field of view tested for all targets at once (same results).
%
%   See also taskSensorsRandomGreedySingleSensor, isTargetVisibleToObserver_FOV.
    if numel(OBS.SensorParameters) > 1
        error("spacefield:tasking:multipleSensors", ...
            "Tasking strategy supports only one sensor per satellite.")
    end
    SP = OBS.SensorParameters;
    if ~isfield(SP, "pointingDirBody")
        SP.pointingDirBody = [0 0]';
    end
    isUncertain = OPTIONS.isTargetStateUncertain && ~(SP.sensorType == "radar");
    nTrg = size(TRG, 2);
    rObs = OBS.xMat(timestep, 1:3)';
    if nargin < 7
        rTrgMat = getTargetPositionMatrix(TRG, timestep);
    end
    if isUncertain
        rTrgMat = rTrgMat + randn(3, nTrg)' * OPTIONS.positionError;
    end

    % Field of view for all targets at once (as isWithinFOV); the other
    % conditions only for the targets inside it.
    boresight = getCompletePointingDirection(getPointingDirectionInECI(OBS, timestep), SP.pointingDirBody);
    dr = rTrgMat - rObs';
    distance = vecnorm(dr, 2, 2);
    isVisible = acos(dr * boresight ./ distance) < SP.halfFOV;
    if isUncertain
        isVisible = isVisible & distance >= OPTIONS.positionError * SP.FOV;
    end
    for k = find(isVisible)'
        isVisible(k) = isTargetVisibleToObserver_FOR(rTrgMat(k, :)', rObs, dirSun, TRG(k).D_t, SP);
    end

    weights = double(isVisible);
    weights(isVisible & prevObsTrgCrossVisibilityVec(:) ~= 0) = OPTIONS.valueOfPreviouslyObserved;
    nObservedTargets = nnz(isVisible);
    nWeightedTargets = sum(weights);
    taggedTargets = find(weights > 0)';
    targetWeights = weights(taggedTargets)';
end
