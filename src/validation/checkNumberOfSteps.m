function checkNumberOfSteps(label, S, name, nSteps)
% CHECKNUMBEROFSTEPS Check that a trajectory field covers the time grid.
%
%   checkNumberOfSteps(label, S, name, nSteps) raises
%   spacefield:validation:wrongSize if S(k).(name) has fewer than nSteps rows.
    for k = 1:numel(S)
        if size(S(k).(name), 1) < nSteps
            error("spacefield:validation:wrongSize", ...
                "%s(%d).%s has %d rows but the time grid has %d steps.", ...
                label, k, name, size(S(k).(name), 1), nSteps);
        end
    end
end
