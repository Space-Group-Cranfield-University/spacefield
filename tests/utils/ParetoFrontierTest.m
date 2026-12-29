classdef ParetoFrontierTest < matlab.unittest.TestCase
    % PARETOFRONTIERTEST Tests for estimateParetoFrontier (cost-fitness front).
    %   Reference: hand-computed front of a small sample.

    methods (TestClassSetup)
        function addLibraryToPath(~)
            setupSpacefield();
        end
    end

    methods (Test)
        function testCostFitnessFrontIsStaircaseOverIntegerGrid(testCase)
            % Fails if the front is not the best coverage reached with at most
            % nSat satellites, on every integer nSat between the extremes, or if
            % the two outputs differ in length (regression test).
            nSat = [5, 2, 4, 2, 7, 3, 9];
            coverage = [0.50, 0.10, 0.40, 0.20, 0.45, 0.15, 0.80];
            [nSatFront, coverageFront] = estimateParetoFrontier(nSat, coverage);
            testCase.verifyEqual(nSatFront, 2:9);
            testCase.verifyEqual(coverageFront, [0.20 0.20 0.40 0.50 0.50 0.50 0.50 0.80], "AbsTol", 1e-15);
        end
    end
end
