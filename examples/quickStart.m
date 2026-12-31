% QUICKSTART Track 50 objects with a small optical constellation.
%   Builds a Walker constellation and a synthetic debris population,
%   simulates one hour of greedy tasking with the orbit filter running and
%   prints the main metrics. Takes about half a minute and needs no data files.
%
%   Run: setupSpacefield; quickStart (from the examples folder)

rng(1);                          % repeatable random numbers
timeVec = 0:30:3600;             % [s]

% Observers: 4 planes x 5 satellites at 600 km, 80 deg, with a 20 deg field of view
Walker = struct("h", 600, "nOrb", 4, "nSatOrb", 5, "in", deg2rad(80), "F", 1);
Sensor = getReducedSensorParameters(deg2rad(20), "optical");
OBS = initializeWalkerConstellation(Walker, Sensor);
OBS = propagateConstellation(timeVec, OBS);
OBS = setInitialPointingDirections(timeVec, OBS);

% Targets: 50 near-circular orbits between 650 and 850 km, 0.1 to 1 m
nTrg = 50;
for k = nTrg:-1:1
    kep = [6371 + 650 + 200*rand; 1e-3; deg2rad(70 + 30*rand); 2*pi*rand(3, 1)];
    TRG(k) = initializeSingleTarget(kep, 10^(-rand));
end
TRG = propagateTargetPopulation(timeVec, TRG);
TRG = initializeAllTargetStateEstimates(TRG, timeVec);

% Simulation and metrics
dirSunMat = propagateDirSun(timeVec, [1 0 0]');     % March equinox
OPTIONS = struct("verbose", 0, "taskingStrategy", "random-greedy", "filterFlag", 1);
HISTORY = simulateNetwork(timeVec, OBS, TRG, dirSunMat, OPTIONS);
METRICS = computeSimulationMetrics(HISTORY);

fprintf("Targets seen at least once: %d of %d\n", METRICS.nTrackedTargetsVec(end), nTrg);
fprintf("Tracks: %d, median length %.0f s\n", numel(METRICS.allTrackLengths), median(METRICS.allTrackLengths));
fprintf("Median position error while tracked: %.2f km\n", METRICS.medianEstimationErrorUnderTracking);
