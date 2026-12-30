function OBS = taskSensorsRandomGreedy(timestep, OBS, TRG, prevObsTrgCrossVisibilityMat, dirSun, OPTIONS)
% TASKSENSORSRANDOMGREEDY Randomised greedy tasking (per sensor or whole network).
%
%   OBS = taskSensorsRandomGreedy(timestep, OBS, TRG, prevVisibilityMat, dirSun, OPTIONS)
%   picks, among random pointing changes, the one that sees the most
%   (weighted) targets: for each sensor separately, or for the whole
%   network when OPTIONS.optimizeForCompleteNetwork is true. Pointing must
%   start within the bounds of OPTIONS.
%
%   See also taskSensorsRandomGreedySingleSensor, taskSensorsRandomGreedyNetwork,
%   getStandardGreedyOptions.
    arguments
        timestep
        OBS
        TRG
        prevObsTrgCrossVisibilityMat
        dirSun
        OPTIONS = []
    end
    if isempty(OPTIONS)
        OPTIONS = getStandardGreedyOptions;
    end
    
    if OPTIONS.optimizeForCompleteNetwork
        OBS = taskSensorsRandomGreedyNetwork...
        (timestep, OBS, TRG, prevObsTrgCrossVisibilityMat, dirSun, OPTIONS);
    else
        OBS = taskSensorsRandomGreedySingleSensor...
        (timestep, OBS, TRG, prevObsTrgCrossVisibilityMat, dirSun, OPTIONS);
    end
end