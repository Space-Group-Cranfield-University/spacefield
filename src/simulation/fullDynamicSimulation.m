function [RESULTS, TRG, OBS] = ...
        fullDynamicSimulation(timeVec, OBS, TRG, dirSunMat, OPTIONS)
% FULLDYNAMICSIMULATION Run tasking, visibility and estimation over a time grid.
%
%   [RESULTS, TRG, OBS] = fullDynamicSimulation(timeVec, OBS, TRG, dirSunMat)
%   tasks the sensors at every step after the first, computes the
%   observer-target visibility, optionally runs the UKF on the targets and
%   post-processes tracks and metrics.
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
%   See also taskSensors, fullObsTrgVisibilityTest, updateAllTargetStates,
%   computeTrackQualityMetrics, computeNumberOfWellTrackedTargets.
    if nargin < 5
        OPTIONS = getStandardSimulationOptions;
    end
    if nargin < 4 || isempty(dirSunMat)
        error("spacefield:simulation:missingSunDirection", ...
            "dirSunMat (N,3) is required (see propagateDirSun).");
    end
    if ~isfield(OPTIONS, "verbose")
        OPTIONS.verbose = getStandardSimulationOptions().verbose;
    end
    if ~isfield(OPTIONS, "taskingStrategy")
        OPTIONS.taskingStrategy = ...
            getStandardSimulationOptions().taskingStrategy;
    end
    if ~isfield(OPTIONS, "filterFlag")
        OPTIONS.filterFlag = getStandardSimulationOptions().filterFlag;
    end
    if ~isfield(OPTIONS, "postProcessing")
        OPTIONS.postProcessing = ...
            getStandardSimulationOptions().postProcessing;
    end
    if ~isfield(OPTIONS, "getCoverage")
        OPTIONS.getCoverage = getStandardSimulationOptions().getCoverage;
    end
    if ~isfield(OPTIONS, "maxOrbitalFraction")
        OPTIONS.maxOrbitalFraction = ...
            getStandardSimulationOptions().maxOrbitalFraction;
    end
    if ~isfield(OPTIONS, "minTrackLength")
        OPTIONS.minTrackLength = ...
            getStandardSimulationOptions().minTrackLength;
    end
    if ~isfield(OPTIONS, "TASKING_OPTIONS")
        OPTIONS.TASKING_OPTIONS = getStandardGreedyOptions;
    end
    if ~isfield(OPTIONS, "nStepAlert")
        OPTIONS.nStepAlert = 100;
    end

    deltaT = timeVec(2) - timeVec(1);
    timer = tic;
    sensorActivationMat = zeros(size(OBS, 2), size(timeVec, 2));
    targetVisibilityMat = zeros(size(TRG, 2), size(timeVec, 2));
    ObsTrgCrossVisibilityMat = zeros(size(OBS, 2), size(TRG, 2));
    bestAvailableSensor = string(zeros(size(TRG, 2), size(timeVec, 2)));
    for j = 1:size(timeVec, 2)
        % Task sensor (this is the most computationally expensive step if
        % using a complex tasking strategy). Step 1 keeps the initial pointing.
        if j > 1
            OBS = taskSensors...
                (j, OBS, OPTIONS.taskingStrategy, TRG, ...
                ObsTrgCrossVisibilityMat, dirSunMat(j, :)', ...
                OPTIONS.TASKING_OPTIONS);
        end

        % Compute which targets are visible to which observers.
        ObsTrgCrossVisibilityMat    = fullObsTrgVisibilityTest...
                                    (j, OBS, TRG, dirSunMat);
        ObservationList(j).currentObservations = getCurrentObservations(ObsTrgCrossVisibilityMat);
        sensorActivationMat(:, j)   = sum(ObsTrgCrossVisibilityMat, 2);
        targetVisibilityMat(:, j)   = sum(ObsTrgCrossVisibilityMat', 2);
        for k = 1:size(TRG, 2)
            for i = 1:size(OBS, 2)
                sensorType = OBS(i).SensorParameters.sensorType;
                if ObsTrgCrossVisibilityMat(i, k) && sensorType == "radar"
                    bestAvailableSensor(k, j) = sensorType;
                    break
                elseif ObsTrgCrossVisibilityMat(i, k) && sensorType == "optical"
                    bestAvailableSensor(k, j) = sensorType;
                end
            end
        end

        % Apply Kalman filtering using the available measurements.
        % Computationally expensive, therfore it is possible to disable
        % if one does not want the estimated states and covariances but
        % only metrics such as number of tracks, track length, and so
        % on.
        if OPTIONS.filterFlag && j > 1
            TRG = updateAllTargetStates...
                (j, deltaT, TRG, OBS, ObsTrgCrossVisibilityMat);
        end

        % Display step
        if OPTIONS.verbose && ~mod(j, OPTIONS.nStepAlert)
            disp("Current timestep: "+ string(j) + " / "+string(size(timeVec, 2))+", time elapsed [s]: "+toc(timer))
        end
    end
    RESULTS.sensorActivationMat = sensorActivationMat; 
    RESULTS.targetVisibilityMat = targetVisibilityMat;
    RESULTS.ObservationList = ObservationList;
    if OPTIONS.verbose
        disp("Simulation complete, time [s]: "+toc(timer)+", current datetime: "+string(datetime))
    end
    timer = tic;
    if OPTIONS.postProcessing
        [TRG, ~, ~, ~, nTrackVec, ~, ~, allTrackLengths, allTbts] = ...
            computeTrackQualityMetrics(TRG, targetVisibilityMat, deltaT);
        [nTrackedTargets, nTrackedTargetsVec] = ...
            computeNumberOfTargetsTrackedOnce(targetVisibilityMat);
        [TRG, nWellTracked, nWellTrackedVec, isWellTrackedMat] = ...
            computeNumberOfWellTrackedTargets...
            (TRG, targetVisibilityMat, bestAvailableSensor, deltaT, OPTIONS.minTrackLength);
        completeness = computeCompleteness(targetVisibilityMat);
        RESULTS.nTrackVec = nTrackVec;
        RESULTS.allTrackLengths = allTrackLengths;
        RESULTS.allTbts = allTbts;
        RESULTS.nTrackedTargets = nTrackedTargets;
        RESULTS.nTrackedTargetsVec = nTrackedTargetsVec;
        RESULTS.nWellTracked = nWellTracked;
        RESULTS.nWellTrackedVec = nWellTrackedVec;
        RESULTS.isWellTrackedMat = isWellTrackedMat;
        RESULTS.completeness = completeness;
        if OPTIONS.getCoverage
            if ~isfield(OPTIONS, "timeVecCoverage") || ~isfield(OPTIONS, "dirSun0")
                error("spacefield:simulation:missingCoverageOptions", ...
                    "getCoverage needs OPTIONS.timeVecCoverage and OPTIONS.dirSun0.");
            end
            [~, ~, dailyCoverageVec] = ...
                getDailyCoverage(OPTIONS.timeVecCoverage, OBS, OPTIONS.dirSun0);
            RESULTS.dailyCoverageVec = dailyCoverageVec;
        end
        if OPTIONS.filterFlag
            [~, estimationErrorMat, ~, normalizedEstimationErrorVec] = ...
                computeEstimationError(timeVec, TRG);
            [meanEstimationErrorUnderTracking, ...
                meanEstimationErrorUnderTrackingVec, ...
                medianEstimationErrorUnderTracking, ...
                medianEstimationErrorUnderTrackingVec] = ...
                computeEstimationErrorUnderTracking...
                (estimationErrorMat, targetVisibilityMat);
            RESULTS.estimationErrorMat = estimationErrorMat;
            RESULTS.normalizedEstimationErrorVec = ...
                normalizedEstimationErrorVec;
            RESULTS.meanEstimationErrorUnderTrackingVec = ...
                meanEstimationErrorUnderTrackingVec;
            RESULTS.meanEstimationErrorUnderTracking = ...
                meanEstimationErrorUnderTracking;
            RESULTS.medianEstimationErrorUnderTrackingVec = ...
                medianEstimationErrorUnderTrackingVec;
            RESULTS.medianEstimationErrorUnderTracking = ...
                medianEstimationErrorUnderTracking;
        end
    end
    if OPTIONS.verbose
        disp("Post-processing complete, time [s]: "+toc(timer))
    end
end