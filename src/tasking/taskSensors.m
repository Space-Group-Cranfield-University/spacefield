function OBS = taskSensors...
    (timestep, OBS, taskingStrategy, TRG, prevObsTrgCrossVisibilityMat, ...
    dirSun, OPTIONS)
% TASKSENSORS Set the pointing of all observers at one step.
%
%   OBS = taskSensors(timestep, OBS, strategy, TRG, prevVisibilityMat, dirSun, OPTIONS)
%   dispatches to the tasking strategy: "static" (keep the previous
%   pointing), "random-greedy" (taskSensorsRandomGreedy) or "single-target"
%   (taskSensorsSingleTarget). strategy defaults to "static".
%
%   Inputs:
%     timestep          - (1,1) index (>= 2: uses the previous pointing)
%     OBS               - (1,S) observers
%     strategy          - string
%     TRG               - (1,M) targets
%     prevVisibilityMat - (S,M) visibility at the previous step
%     dirSun            - (3,1) unit Sun direction in ECI
%     OPTIONS           - greedy options
%
%   An unknown strategy name raises spacefield:tasking:unknownStrategy
%   (until 2026-12-30 it did nothing).
    if nargin < 7
        OPTIONS = [];
    end
    if nargin < 6
        dirSun = [];
    end
    if nargin < 5
        prevObsTrgCrossVisibilityMat = [];
    end
    if nargin < 4
        TRG = [];
    end
    if nargin < 3
        taskingStrategy = "static";
    end

    if strcmp(taskingStrategy, "static")
        OBS = taskSensorsStatic(timestep, OBS);
    elseif strcmp(taskingStrategy, "random-greedy")
        OBS = taskSensorsRandomGreedy...
            (timestep, OBS, TRG, prevObsTrgCrossVisibilityMat, dirSun, OPTIONS);
    elseif strcmp(taskingStrategy, "single-target")
        OBS = taskSensorsSingleTarget...
            (timestep, OBS, TRG);
    else
        error("spacefield:tasking:unknownStrategy", ...
            "Unknown tasking strategy ""%s"" (static, random-greedy, single-target).", ...
            taskingStrategy);
    end
end