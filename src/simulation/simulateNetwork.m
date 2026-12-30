function HISTORY = simulateNetwork(timeVec, OBS, TRG, dirSunMat, OPTIONS)
% SIMULATENETWORK Simulate tasking, observations and filtering over a time grid.
%
%   HISTORY = simulateNetwork(timeVec, OBS, TRG, dirSunMat, OPTIONS) tasks
%   the sensors at every step after the first, computes the observer-target
%   visibility and, with OPTIONS.filterFlag, updates the target estimates.
%   Everything that changes with time is returned in HISTORY; the inputs
%   describe the scenario and are not modified. Use
%   computeSimulationMetrics(HISTORY) for tracks, completeness and errors.
%
%   Inputs:
%     timeVec   - (1,N) uniform time grid [s]
%     OBS       - (1,S) propagated observers with initial pointing (fields:
%                 see validateObservers)
%     TRG       - (1,M) propagated targets (fields: see validateTargets);
%                 with filterFlag also the initial estimate
%                 (initializeAllTargetStateEstimates)
%     dirSunMat - (N,3) unit Sun direction in ECI per step
%     OPTIONS   - verbose, taskingStrategy, filterFlag, TASKING_OPTIONS,
%                 nStepAlert; missing fields take the default values
%                 (completeSimulationOptions)
%
%   Outputs:
%     HISTORY - struct with
%       timeVec             (1,N) [s]
%       sensorActivationMat (S,N) targets seen by each observer
%       targetVisibilityMat (M,N) observers seeing each target
%       bestAvailableSensor (M,N) string: "radar" if any radar sees the
%                           target, else "optical", else "0"
%       ObservationList     (1,N) struct, .currentObservations (K,2)
%                           [observer, target] pairs
%       Pointing            (1,S) struct: pointingMat (N,3),
%                           pointingAzElMat, pointingFrame
%       Targets             (1,M) struct: a [km]; with filterFlag also
%                           xMatEst (N,6), P (6,6,N) and the position
%                           errors positionErrorMat (N,3) [km]
%                           (estimate - truth)
%
%   Notes:
%     Step 1 is evaluated with the initial pointing; tasking starts at step
%     2 and uses the visibility of the previous step. The filter starts at
%     step 2 from the initial estimate.
%
%   See also computeSimulationMetrics, fullDynamicSimulation, taskSensors,
%   fullObsTrgVisibilityTest, updateAllTargetStates.
    arguments
        timeVec (1,:) double
        OBS
        TRG
        dirSunMat = []
        OPTIONS = struct()
    end
    OPTIONS = completeSimulationOptions(OPTIONS);
    nSteps = size(timeVec, 2);
    if size(dirSunMat, 1) < nSteps || size(dirSunMat, 2) ~= 3
        error("spacefield:simulation:missingSunDirection", ...
            "dirSunMat (N,3) is required for every time step (see propagateDirSun).");
    end
    validateObservers(OBS, nSteps, ["xMat", "pointingMat", "pointingFrame", "SensorParameters"]);
    validateTargets(TRG, nSteps, ["xMat", "D_t", "a"]);
    if OPTIONS.filterFlag
        validateTargets(TRG, nSteps, ["xMatEst", "P"]);
    end

    deltaT = timeVec(2) - timeVec(1);
    timer = tic;
    HISTORY.timeVec = timeVec;
    HISTORY.sensorActivationMat = zeros(size(OBS, 2), nSteps);
    HISTORY.targetVisibilityMat = zeros(size(TRG, 2), nSteps);
    HISTORY.bestAvailableSensor = string(zeros(size(TRG, 2), nSteps));
    ObsTrgCrossVisibilityMat = zeros(size(OBS, 2), size(TRG, 2));
    for j = 1:nSteps
        % Tasking: the most expensive step with a complex strategy.
        if j > 1
            OBS = taskSensors(j, OBS, OPTIONS.taskingStrategy, TRG, ...
                ObsTrgCrossVisibilityMat, dirSunMat(j, :)', OPTIONS.TASKING_OPTIONS);
        end

        % Which targets are visible to which observers.
        ObsTrgCrossVisibilityMat = fullObsTrgVisibilityTest(j, OBS, TRG, dirSunMat);
        HISTORY.ObservationList(j).currentObservations = getCurrentObservations(ObsTrgCrossVisibilityMat);
        HISTORY.sensorActivationMat(:, j) = sum(ObsTrgCrossVisibilityMat, 2);
        HISTORY.targetVisibilityMat(:, j) = sum(ObsTrgCrossVisibilityMat, 1)';
        HISTORY.bestAvailableSensor(:, j) = getBestSensor(OBS, ObsTrgCrossVisibilityMat);

        % Kalman filter with the available measurements (optional: tracks and
        % completeness do not need it).
        if OPTIONS.filterFlag && j > 1
            TRG = updateAllTargetStates(j, deltaT, TRG, OBS, ObsTrgCrossVisibilityMat);
        end

        if OPTIONS.verbose && ~mod(j, OPTIONS.nStepAlert)
            disp("Current timestep: " + string(j) + " / " + string(nSteps) + ", time elapsed [s]: " + toc(timer))
        end
    end
    if OPTIONS.verbose
        disp("Simulation complete, time [s]: " + toc(timer) + ", current datetime: " + string(datetime))
    end

    for k = size(OBS, 2):-1:1
        for name = ["pointingMat", "pointingAzElMat", "pointingFrame"]
            if isfield(OBS, name)
                HISTORY.Pointing(k).(name) = OBS(k).(name);
            end
        end
    end
    for k = size(TRG, 2):-1:1
        HISTORY.Targets(k).a = TRG(k).a;
        if OPTIONS.filterFlag
            HISTORY.Targets(k).xMatEst = TRG(k).xMatEst;
            HISTORY.Targets(k).P = TRG(k).P;
            HISTORY.Targets(k).positionErrorMat = ...
                TRG(k).xMatEst(1:nSteps, 1:3) - TRG(k).xMat(1:nSteps, 1:3);
        end
    end
end

function best = getBestSensor(OBS, ObsTrgCrossVisibilityMat)
% Best sensor type that sees each target: radar over optical, "0" if none.
    best = string(zeros(size(ObsTrgCrossVisibilityMat, 2), 1));
    sensorType = strings(size(OBS, 2), 1);
    for i = 1:size(OBS, 2)
        sensorType(i) = OBS(i).SensorParameters(1).sensorType;
    end
    for type = ["optical", "radar"]
        best(any(ObsTrgCrossVisibilityMat(sensorType == type, :), 1)) = type;
    end
end
