function [RESULTS, TRG, OBS] = ...
        fullDynamicSimulation(timeVec, OBS, TRG, dirSunMat, OPTIONS)
% FULLDYNAMICSIMULATION Run tasking, visibility and estimation over a time grid.
%
%   [RESULTS, TRG, OBS] = fullDynamicSimulation(timeVec, OBS, TRG, dirSunMat)
%   tasks the sensors at every step after the first, computes the
%   observer-target visibility, optionally runs the UKF on the targets and
%   post-processes tracks and metrics. It combines simulateNetwork and
%   computeSimulationMetrics and copies the results into RESULTS, TRG and
%   OBS; new code can call those two functions directly.
%   [...] = fullDynamicSimulation(..., OPTIONS) uses the given options
%   (missing fields are taken from getStandardSimulationOptions).
%
%   Inputs:
%     timeVec   - (1,N) uniform time grid [s]
%     OBS       - (1,S) observers, propagated (.xMat (N,6) ECI [km, km/s]),
%                 with pointing initialised (setInitialPointingDirections)
%                 and .SensorParameters
%     TRG       - (1,M) targets, propagated (.xMat), with .D_t size, .a
%                 semi-major axis [km]; .xMatEst and .P if OPTIONS.filterFlag
%     dirSunMat - (N,3) unit Sun direction in ECI per step (required)
%     OPTIONS   - struct: verbose, taskingStrategy ("static",
%                 "random-greedy", "single-target"), filterFlag,
%                 postProcessing, getCoverage (needs timeVecCoverage and
%                 dirSun0), minTrackLength [s], TASKING_OPTIONS
%                 (getStandardGreedyOptions), nStepAlert
%
%   Outputs:
%     RESULTS - struct: sensorActivationMat (S,N), targetVisibilityMat (M,N)
%               (number of observers seeing each target), ObservationList;
%               with postProcessing: track counts and lengths [s], times
%               between tracks [s], targets tracked once, well-tracked
%               counts and matrix, completeness; with filterFlag: estimation
%               error matrix [km] and mean/median errors under tracking
%     TRG     - targets with .track (and estimates if filtered)
%     OBS     - observers with the pointing history set by the tasking
%
%   Notes:
%     Step 1 is evaluated with the initial pointing; tasking starts at step
%     2 and uses the visibility of the previous step. The filter starts at
%     step 2 from the initial estimate.
%
%   History (2026-12-30): step 1 was not evaluated; getCoverage used
%   undefined variables; a missing dirSunMat failed late; the
%   internal tic/toc reset the caller's timer; OPTIONS.nStepAlert was
%   always reset to 100.
%
%   See also simulateNetwork, computeSimulationMetrics, taskSensors, fullObsTrgVisibilityTest, updateAllTargetStates,
%   computeTrackQualityMetrics, computeNumberOfWellTrackedTargets.
    arguments
        timeVec
        OBS
        TRG
        dirSunMat = []
        OPTIONS = getStandardSimulationOptions
    end
    OPTIONS = completeSimulationOptions(OPTIONS);
    if OPTIONS.postProcessing && OPTIONS.getCoverage && ...
            ~(isfield(OPTIONS, "timeVecCoverage") && isfield(OPTIONS, "dirSun0"))
        error("spacefield:simulation:missingCoverageOptions", ...
            "getCoverage needs OPTIONS.timeVecCoverage and OPTIONS.dirSun0.");
    end

    HISTORY = simulateNetwork(timeVec, OBS, TRG, dirSunMat, OPTIONS);
    RESULTS.sensorActivationMat = HISTORY.sensorActivationMat;
    RESULTS.targetVisibilityMat = HISTORY.targetVisibilityMat;
    RESULTS.ObservationList = HISTORY.ObservationList;
    OBS = copyFields(OBS, HISTORY.Pointing, ["pointingMat", "pointingAzElMat"]);
    TRG = copyFields(TRG, HISTORY.Targets, ["xMatEst", "P"]);

    timer = tic;
    if OPTIONS.postProcessing
        METRICS = computeSimulationMetrics(HISTORY, OPTIONS.minTrackLength);
        [TRG.track] = METRICS.tracks{:};
        METRICS = rmfield(METRICS, "tracks");
        for name = string(fieldnames(METRICS))'
            RESULTS.(name) = METRICS.(name);
        end
        if OPTIONS.getCoverage
            [~, ~, RESULTS.dailyCoverageVec] = ...
                getDailyCoverage(OPTIONS.timeVecCoverage, OBS, OPTIONS.dirSun0);
        end
    end
    if OPTIONS.verbose
        disp("Post-processing complete, time [s]: " + toc(timer))
    end
end

function S = copyFields(S, Source, names)
% Copy the fields that Source has into the struct array S.
    for name = names(isfield(Source, names))
        [S.(name)] = Source.(name);
    end
end
