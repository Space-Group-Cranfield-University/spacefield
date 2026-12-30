function OPTIONS = getStandardSimulationOptions()
% GETSTANDARDSIMULATIONOPTIONS Default options of fullDynamicSimulation.
%
%   OPTIONS = getStandardSimulationOptions() returns verbose = 1,
%   taskingStrategy = "static", filterFlag = 0, postProcessing = 1,
%   getCoverage = 0, maxOrbitalFraction = 0.5 (unused by the simulation)
%   and minTrackLength = 120 s.
%
%   See also fullDynamicSimulation, getStandardGreedyOptions.
    OPTIONS.verbose = 1;
    OPTIONS.taskingStrategy = "static";
    OPTIONS.filterFlag = 0;
    OPTIONS.postProcessing = 1;
    OPTIONS.getCoverage = 0;
    OPTIONS.maxOrbitalFraction = 0.5;
    OPTIONS.minTrackLength = 120;
end