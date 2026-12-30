function [nObservedTargets, nWeightedTargets, taggedTargets, targetWeights] = ...
                countTaskingVisibilityOverTargetPopulation...
                (timestep, OBS, TRG, prevObsTrgCrossVisibilityVec, dirSun, ...
                OPTIONS)
% COUNTTASKINGVISIBILITYOVERTARGETPOPULATION Score one pointing of one sensor.
%
%   [nObserved, nWeighted, tagged, weights] = countTaskingVisibilityOverTargetPopulation(
%       timestep, OBS, TRG, prevVisibilityVec, dirSun, OPTIONS)
%   counts the targets visible with the observer's pointing at `timestep`.
%   Targets seen at the previous step are weighted by
%   OPTIONS.valueOfPreviouslyObserved. With OPTIONS.isTargetStateUncertain,
%   optical sensors see target positions perturbed by Gaussian noise of
%   OPTIONS.positionError [km] per axis.
%
%   Inputs:
%     timestep          - (1,1) time-step index
%     OBS               - (1,1) observer (one sensor only)
%     TRG               - (1,M) targets with .xMat and .D_t
%     prevVisibilityVec - (1,M) visibility of this observer at the previous step
%     dirSun            - (3,1) unit Sun direction in ECI
%     OPTIONS           - greedy options (getStandardGreedyOptions)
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
%
%   See also taskSensorsRandomGreedySingleSensor, isTargetVisibleToObserver_FOV.
    nObservedTargets = 0;
    nWeightedTargets = 0;
    taggedTargets = [];
    targetWeights = [];
    if numel(OBS.SensorParameters) > 1
        error("spacefield:tasking:multipleSensors", ...
            "Tasking strategy supports only one sensor per satellite.")
    end
    rObs = OBS.xMat(timestep, 1:3)';
    for k = 1:size(TRG, 2)
        % Pointing direction must be converted to ECI to work within
        % visibility function.
        dirPointing = getPointingDirectionInECI(OBS, timestep);
        rTrg = TRG(k).xMat(timestep, 1:3)';
        if OPTIONS.isTargetStateUncertain ...
                && ~(OBS.SensorParameters.sensorType == "radar")
            rTrg = rTrg + randn(3, 1) * OPTIONS.positionError;
        end
        if OPTIONS.isTargetStateUncertain...
                && norm(rTrg - rObs) < OPTIONS.positionError * OBS.SensorParameters.FOV ...
                && ~(OBS.SensorParameters.sensorType == "radar")
            currTargetVisibility = 0;
        else
            currTargetVisibility = ...
                isTargetVisibleToObserver_FOV...
                (rTrg, rObs, ...
                dirPointing, dirSun, TRG(k).D_t, ...
                OBS.SensorParameters);
        end
        nObservedTargets = nObservedTargets + currTargetVisibility;
        if prevObsTrgCrossVisibilityVec(k)
            currTargetVisibility = ...
                currTargetVisibility * OPTIONS.valueOfPreviouslyObserved;
        end
        if currTargetVisibility > 0
            taggedTargets = [taggedTargets, k];
            targetWeights = [targetWeights, currTargetVisibility];
        end
        nWeightedTargets = nWeightedTargets + currTargetVisibility;
    end
end