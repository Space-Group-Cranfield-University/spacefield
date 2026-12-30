function OBS = taskSensorsRandomGreedySingleSensor...
    (timestep, OBS, TRG, prevObsTrgCrossVisibilityMat, dirSun, OPTIONS)
% TASKSENSORSRANDOMGREEDYSINGLESENSOR Randomised greedy tasking, one sensor at a time.
%
%   OBS = taskSensorsRandomGreedySingleSensor(timestep, OBS, TRG, prevVisibilityMat, dirSun, OPTIONS)
%   for each observer, evaluates the current pointing and OPTIONS.nSamples-1
%   random changes (constrained: sampleAzElGivenMaxSlewAngle; otherwise
%   uniform within +-maxSlewAngle per angle) and keeps the one with the
%   highest weighted number of visible targets. With OPTIONS.lowPower,
%   optical observers in eclipse keep their pointing.
%
%   Outputs:
%     OBS - observers with .pointingMat and .pointingAzElMat at `timestep`
%
%   Known issues:
%     The unit-vector check compares all of [r; ra; dec] with 1.

    for k = 1:size(OBS, 2)
        if max(size(OBS(k).SensorParameters)) > 1
            error("Tasking strategy supports only one sensor per satellite.")
        end
        prevPointingDir = OBS(k).pointingMat(timestep - 1, :)';
        prevAzEl = convertPositionToRaDec(prevPointingDir);
        if abs(prevAzEl - 1) > 1e-6
            warning("unit vector not unitary")
        end
        prevAzEl = prevAzEl(2:3);
        bestWeightedTargets = 0;
        bestPointingDir = prevPointingDir;
        bestAzEl = prevAzEl;
        if OPTIONS.constrained
            deltaAzElVec = sampleAzElGivenMaxSlewAngle(prevAzEl, OPTIONS);
        else
            %deltaAzElVec = rand([2, OPTIONS.nSamples]) .* deg2rad(90) - [0; deg2rad(45)];
            deltaAzElVec = (2*rand(2,OPTIONS.nSamples)-1) * OPTIONS.maxSlewAngle;
        end
        if ~OPTIONS.lowPower || ~isEclipsed(OBS(k).xMat(timestep, 1:3)', dirSun) ...
                || OBS(k).SensorParameters.sensorType == "radar"
            for j = 1:OPTIONS.nSamples
                % We first check static pointing to avoid slewing when 
                % unnecessary.
                if j > 1
                    deltaAzEl = deltaAzElVec(:,j);
                else
                    deltaAzEl = [0;0];
                end
                newAzEl = prevAzEl + deltaAzEl;
                newPointingDir = convertRaDecToPosition([1; newAzEl]);
                OBS(k).pointingMat(timestep, :) = newPointingDir';
                [~, nWeightedTargets, ~] = ...
                    countTaskingVisibilityOverTargetPopulation...
                    (timestep, OBS(k), TRG, prevObsTrgCrossVisibilityMat(k, :), ...
                    dirSun, OPTIONS);
                % We select the pointing direction that maximizes the number of
                % observed targets for the single sensor, weighted over target
                % priority (targets observed at a previous time step have a
                % higher priority).
                if nWeightedTargets > bestWeightedTargets
                    bestWeightedTargets = nWeightedTargets;
                    bestPointingDir = newPointingDir;
                    bestAzEl = newAzEl;
                end
            end
        end
        OBS(k).pointingMat(timestep, :) = bestPointingDir';
        OBS(k).pointingAzElMat(timestep, :) = bestAzEl';
    end
end