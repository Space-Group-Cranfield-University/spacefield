classdef ValidationTest < matlab.unittest.TestCase
    % VALIDATIONTEST Tests for the observer and target struct checks.
    %
    %   Run: setupSpacefield; runtests("tests/validation/ValidationTest.m")

    properties
        OBS
        TRG
    end

    methods (TestClassSetup)
        function buildScenario(testCase)
            setupSpacefield();
            timeVec = 0:60:240;
            testCase.OBS = propagateConstellation(timeVec, initializeWalkerConstellation());
            testCase.TRG = initializeSingleTarget([7100; 1e-3; 1; 0; 0; 0], 0.5);
        end
    end

    methods (Test)
        function testLibraryStructsAreAccepted(testCase)
            % Fails if structs built by the library itself are rejected
            % (constellation and ground network).
            fields = ["xMat", "pointingMat", "pointingFrame", "SensorParameters"];
            validateObservers(testCase.OBS, 5, ["kep", "T", "x0", fields]);
            GND = initializeGroundNetwork([0 0; 1 0.5], getStandardRadar());
            validateObservers(propagateGroundNetwork(0:60:240, GND), 5, fields);
            validateTargets(testCase.TRG, [], ["kep", "a", "x0", "D_t"]);
        end

        function testWrongStructsAreRejected(testCase)
            % Fails if a missing or empty field, a wrong size, a short
            % trajectory, an unknown sensor type or a non-struct passes.
            id = "spacefield:validation:";
            testCase.verifyError(@() validateTargets(testCase.TRG, [], "xMat"), id + "missingField");
            bad = testCase.OBS;
            bad(2).T = [];
            testCase.verifyError(@() validateObservers(bad, [], "T"), id + "missingField");
            bad = testCase.OBS;
            bad(3).xMat = bad(3).xMat(:, 1:3);
            testCase.verifyError(@() validateObservers(bad, 5, "xMat"), id + "wrongSize");
            testCase.verifyError(@() validateObservers(testCase.OBS, 6, "xMat"), id + "wrongSize");
            bad = testCase.OBS;
            bad(1).SensorParameters.sensorType = "lidar";
            testCase.verifyError(@() validateObservers(bad, [], "SensorParameters"), id + "unknownSensorType");
            testCase.verifyError(@() validateObservers([], [], "kep"), id + "notStruct");
        end
    end
end
