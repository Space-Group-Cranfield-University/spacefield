classdef SimulationTest < matlab.unittest.TestCase
    % SIMULATIONTEST Tests for simulateNetwork, computeSimulationMetrics and the wrapper.
    %   Scenario: 6 satellites at 700 km with a wide field of view and 4
    %   targets close to them, 20 steps of 60 s, greedy tasking and filter.
    %
    %   Run: setupSpacefield; runtests("tests/simulation/SimulationTest.m")

    properties
        timeVec = 0:60:1140
        OBS
        TRG
        dirSunMat
        OPTIONS
    end

    methods (TestClassSetup)
        function buildScenario(testCase)
            setupSpacefield();
            rng(1);
            P = struct("h", 700, "nOrb", 2, "nSatOrb", 3, "in", 1.4, "F", 1);
            base = initializeWalkerConstellation(P, getReducedSensorParameters(deg2rad(30)));
            for k = 1:4
                kep = base(k).kep + [50; 0; 0; 0; 0; 0.03];
                target = initializeSingleTarget(kep, 1);
                target.xMat = zeros(20, 6);
                for j = 1:20
                    target.xMat(j, :) = stepKeplerian(target.x0, testCase.timeVec(j))';
                end
                T(k) = target;
            end
            testCase.TRG = initializeAllTargetStateEstimates(T, testCase.timeVec);
            testCase.OBS = setInitialPointingDirections(testCase.timeVec, ...
                propagateConstellation(testCase.timeVec, base));
            testCase.dirSunMat = propagateDirSun(testCase.timeVec, [1 0 0]');
            testCase.OPTIONS = struct("verbose", 0, "taskingStrategy", "random-greedy", "filterFlag", 1);
            testCase.OPTIONS.TASKING_OPTIONS = getStandardGreedyOptions(20);
        end
    end

    methods
        function HISTORY = simulate(testCase)
            rng(2);
            HISTORY = simulateNetwork(testCase.timeVec, testCase.OBS, testCase.TRG, testCase.dirSunMat, testCase.OPTIONS);
        end
    end

    methods (Test)
        function testHistoryIsConsistent(testCase)
            % Fails if the visibility counts, the observation list and the
            % best sensor of one run disagree with each other.
            H = testCase.simulate();
            testCase.verifyGreaterThan(nnz(H.targetVisibilityMat), 0, "no visible target: scenario too weak");
            testCase.verifyEqual(sum(H.sensorActivationMat, 1), sum(H.targetVisibilityMat, 1));
            nListed = arrayfun(@(o) size(o.currentObservations, 1), H.ObservationList);
            testCase.verifyEqual(nListed, sum(H.targetVisibilityMat, 1));
            testCase.verifyEqual(H.bestAvailableSensor == "optical", H.targetVisibilityMat > 0);
        end

        function testRadarIsPreferredOverOptical(testCase)
            % Fails if a target seen by an optical and a radar sensor is not
            % assigned to the radar, whatever the order of the observers.
            two = testCase.OBS([1 1]);
            two(1).SensorParameters = getReducedSensorParameters(deg2rad(30), "radar", "tracking");
            opts = struct("verbose", 0, "taskingStrategy", "single-target");
            [two(1).SensorParameters.maxSlewAngle, two(2).SensorParameters.maxSlewAngle] = deal(pi);
            for order = {[1 2], [2 1]}
                H = simulateNetwork(testCase.timeVec, two(order{1}), testCase.TRG(1), testCase.dirSunMat, opts);
                testCase.verifyTrue(any(H.targetVisibilityMat == 2), "never seen by both: scenario too weak");
                testCase.verifyTrue(all(H.bestAvailableSensor(H.targetVisibilityMat == 2) == "radar"));
            end
        end

        function testWrapperCombinesHistoryAndMetrics(testCase)
            % Fails if fullDynamicSimulation does not return the same
            % numbers as simulateNetwork plus computeSimulationMetrics.
            H = testCase.simulate();
            M = computeSimulationMetrics(H);
            rng(2);
            [R, T, O] = fullDynamicSimulation(testCase.timeVec, testCase.OBS, testCase.TRG, testCase.dirSunMat, testCase.OPTIONS);
            for name = string(fieldnames(rmfield(M, "tracks")))'
                testCase.verifyEqual(R.(name), M.(name), name);
            end
            testCase.verifyEqual({T.track}, M.tracks);
            testCase.verifyEqual({T.xMatEst}, {H.Targets.xMatEst});
            testCase.verifyEqual({O.pointingMat}, {H.Pointing.pointingMat});
        end

        function testMetricsMatchDirectErrorComputation(testCase)
            % Fails if the errors derived from HISTORY differ from
            % computeEstimationError applied to the full targets.
            rng(2);
            [R, T] = fullDynamicSimulation(testCase.timeVec, testCase.OBS, testCase.TRG, testCase.dirSunMat, testCase.OPTIONS);
            [~, errorMat, ~, nees] = computeEstimationError(testCase.timeVec, T);
            testCase.verifyEqual(R.estimationErrorMat, errorMat, "RelTol", 1e-12);
            testCase.verifyEqual(R.normalizedEstimationErrorVec, nees, "RelTol", 1e-12);
        end

        function testMissingInputsErrorEarly(testCase)
            % Fails if a missing Sun direction, unpropagated targets, a
            % missing initial estimate or missing coverage options pass.
            opts = testCase.OPTIONS;
            sim = @(T, sun, o) simulateNetwork(testCase.timeVec, testCase.OBS, T, sun, o);
            testCase.verifyError(@() sim(testCase.TRG, [], opts), "spacefield:simulation:missingSunDirection");
            testCase.verifyError(@() sim(rmfield(testCase.TRG, "xMat"), testCase.dirSunMat, opts), "spacefield:validation:missingField");
            testCase.verifyError(@() sim(rmfield(testCase.TRG, "P"), testCase.dirSunMat, opts), "spacefield:validation:missingField");
            opts.getCoverage = 1;
            testCase.verifyError(@() fullDynamicSimulation(testCase.timeVec, testCase.OBS, testCase.TRG, testCase.dirSunMat, opts), ...
                "spacefield:simulation:missingCoverageOptions");
        end

        function testGreedyTaskingWithoutOptionsUsesDefaults(testCase)
            % Regression test (omitting OPTIONS failed).
            OBS2 = taskSensorsRandomGreedy(2, testCase.OBS(1), testCase.TRG(1), 0, testCase.dirSunMat(2, :)');
            testCase.verifyEqual(vecnorm(OBS2.pointingMat(2, :)), 1, "AbsTol", 1e-12);
        end
    end
end
