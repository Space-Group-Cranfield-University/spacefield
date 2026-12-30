function OPTIONS = completeSimulationOptions(OPTIONS)
% COMPLETESIMULATIONOPTIONS Fill missing simulation options with the defaults.
%
%   OPTIONS = completeSimulationOptions(OPTIONS) keeps the given fields and
%   takes the others from getStandardSimulationOptions; TASKING_OPTIONS
%   defaults to getStandardGreedyOptions and nStepAlert to 100.
%
%   See also getStandardSimulationOptions, simulateNetwork.
    defaults = getStandardSimulationOptions();
    defaults.nStepAlert = 100;
    for name = string(fieldnames(defaults))'
        if ~isfield(OPTIONS, name)
            OPTIONS.(name) = defaults.(name);
        end
    end
    if ~isfield(OPTIONS, "TASKING_OPTIONS")
        OPTIONS.TASKING_OPTIONS = getStandardGreedyOptions;
    end
end
