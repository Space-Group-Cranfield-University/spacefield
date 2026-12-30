function OBS = taskSensorsStatic(timestep, OBS)
% TASKSENSORSSTATIC Keep the previous pointing of every observer.
%
%   OBS = taskSensorsStatic(timestep, OBS) copies row timestep-1 of
%   .pointingMat to row timestep.
    for k = 1:size(OBS, 2)
        OBS(k).pointingMat(timestep, :) = OBS(k).pointingMat(timestep - 1, :);
    end
end