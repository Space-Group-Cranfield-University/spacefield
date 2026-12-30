classdef TrackMetricsTest < matlab.unittest.TestCase
    % TRACKMETRICSTEST Tests for tracks, completeness and well-tracked targets.
    %   Small visibility matrices (targets x time steps) with hand-computed
    %   tracks, counts and well-tracked windows.
    %
    %   Run: setupSpacefield; runtests("tests/performance/TrackMetricsTest.m")

    methods (TestClassSetup)
        function addLibraryToPath(~)
            setupSpacefield();
        end
    end

    methods (Static)
        function TRG = emptyTargets(n)
            TRG = repmat(struct("a", 7000), 1, n);
        end
    end

    methods (Test)
        function testTracksAreMaximalVisibleRuns(testCase)
            % Fails if tracks are not the [first, last] indices of each run
            % of visibility, with a run open at the end closed at the last step.
            vis = [0 1 1 0 1; 1 1 0 0 0; 0 0 0 0 0];
            TRG = extractTracksFromVisibilityMatrix(TrackMetricsTest.emptyTargets(3), vis);
            testCase.verifyEqual(TRG(1).track, [2 3; 5 5]);
            testCase.verifyEqual(TRG(2).track, [1 2]);
            testCase.verifyEmpty(TRG(3).track);
        end

        function testCompletenessIsFractionOfVisibleCells(testCase)
            % Fails if completeness is not the fraction of (target, step)
            % cells with at least one observation, overall and cumulatively.
            [c, cVec] = computeCompleteness([1 0; 1 1]);
            testCase.verifyEqual(c, 0.75);
            testCase.verifyEqual(cVec, [1, 0.75]);
        end

        function testTargetsTrackedOnceCountsCumulatively(testCase)
            % Fails if the number of targets seen at least once up to each
            % step, and its mean over the steps, are wrong.
            [n, nVec] = computeNumberOfTargetsTrackedOnce([0 1 0; 0 0 0; 1 0 0]);
            testCase.verifyEqual(nVec, [1 2 2]);
            testCase.verifyEqual(n, 5/3, "RelTol", 1e-14);
        end

        function testCurrentObservationsListObserverTargetPairs(testCase)
            % Fails if the visibility matrix (observers x targets) is not
            % converted to (observer, target) pairs in column-major order.
            pairs = getCurrentObservations([0 1; 1 1]);
            testCase.verifyEqual(pairs, [2 1; 1 2; 2 2]);
        end

        function testWellTrackedWindowLastsHalfAnOrbitAfterTrack(testCase)
            % Fails if a track of at least minTrackLength does not mark the
            % target well tracked from its start to half an orbit after its end.
            dt_s = 60;
            nSteps = 200;
            vis = zeros(1, nSteps);
            vis(1:3) = 1;
            best = repmat("optical", 1, nSteps);
            [~, ~, ~, isWT] = computeNumberOfWellTrackedTargets( ...
                TrackMetricsTest.emptyTargets(1), vis, best, dt_s, 120);
            T_s = computeOrbitalPeriod(7000);
            lastWT = 3 + floor(0.5 * T_s / dt_s);
            testCase.verifyEqual(find(isWT), 1:lastWT);
        end

        function testShortTrackIsNotWellTracked(testCase)
            % Fails if a track shorter than minTrackLength counts as well tracked.
            vis = [1 1 zeros(1, 50)];
            best = repmat("optical", 1, 52);
            [~, ~, ~, isWT] = computeNumberOfWellTrackedTargets( ...
                TrackMetricsTest.emptyTargets(1), vis, best, 60, 180);
            testCase.verifyEqual(nnz(isWT), 0);
        end
    end

    methods (Test)  % regression tests for fixed bugs
        function testMeanErrorOverWellTrackedTargetsIsComputed(testCase)
            % Fails if the overall mean estimation error over well-tracked
            % (target, step) pairs is not returned (regression test: always 0).
            err = [1 2; 3 4];
            wt = [1 0; 1 1];
            [m, mVec] = computeEstimationErrorOverWellTrackedTargets(err, wt);
            testCase.verifyEqual(mVec, [2 4]);
            testCase.verifyEqual(m, 8/3, "RelTol", 1e-14);
        end
    end
end
