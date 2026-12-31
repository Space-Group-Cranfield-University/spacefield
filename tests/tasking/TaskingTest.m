classdef TaskingTest < matlab.unittest.TestCase
    % TASKINGTEST Tests for sensor tasking, slew sampling and visibility counting.
    %   Geometry: observer at 7000 km on the ECI x-axis, Sun along +x, one
    %   target 300 km above the observer along +z. Pointing in the ECI frame
    %   so no frame rotation is involved. Photometric visibility of the
    %   target is checked with assume(), so the tests cover the tasking logic.
    %
    %   Run: setupSpacefield; runtests("tests/tasking/TaskingTest.m")

    properties
        dirSun = [1; 0; 0]
    end

    methods (TestClassSetup)
        function addLibraryToPath(~)
            setupSpacefield();
        end
    end

    methods
        function [OBS, TRG] = scene(testCase, pointing)
            % One observer pointing along `pointing` (ECI) and two targets:
            % one in front (+z, 300 km) and one behind (-z, 300 km).
            OBS.xMat = [7000, 0, 0, 0, 7.5, 0; 7000, 0, 0, 0, 7.5, 0];
            OBS.pointingMat = [pointing(:)'; pointing(:)'];
            OBS.pointingFrame = "ECI";
            OBS.SensorParameters = getReducedSensorParameters();
            TRG(1).xMat = [7000, 0, 300, 0, 7.5, 0; 7000, 0, 300, 0, 7.5, 0];
            TRG(2).xMat = [7000, 0, -300, 0, 7.5, 0; 7000, 0, -300, 0, 7.5, 0];
            [TRG.D_t] = deal(1);
            % Field-of-regard conditions only (Sun, Earth, photometry); the
            % field-of-view part is what the tests check.
            testCase.assumeTrue(logical(isTargetVisibleToObserver_FOR(TRG(1).xMat(1, 1:3)', ...
                OBS.xMat(1, 1:3)', testCase.dirSun, 1, OBS.SensorParameters)), ...
                "test geometry must make target 1 visible apart from the field of view");
        end
    end

    methods (Test)
        function testStaticTaskingKeepsPreviousPointing(testCase)
            % Fails if static tasking changes the pointing from the previous step.
            OBS.pointingMat = [0.6 0 0.8; 0 0 0];
            OBS = taskSensors(2, OBS, "static");
            testCase.verifyEqual(OBS.pointingMat(2, :), [0.6 0 0.8]);
        end

        function testSlewSamplesRespectElevationBounds(testCase)
            % Fails if sampled elevations leave [minEl, maxEl].
            rng(2);
            options = getStandardGreedyOptions();
            [~, newAzEl] = sampleAzElGivenMaxSlewAngle([0.3; -0.2], options, 2000);
            testCase.verifyGreaterThanOrEqual(min(newAzEl(2, :)), options.minEl);
            testCase.verifyLessThanOrEqual(max(newAzEl(2, :)), options.maxEl);
        end

        function testSlewSamplesWithinMaxAngleAwayFromBounds(testCase)
            % Fails if a sampled direction is more than maxSlewAngle from the
            % previous one when the elevation bounds are not reached.
            rng(3);
            options = getStandardGreedyOptions();
            prev = [0.3; -0.5];
            [~, newAzEl] = sampleAzElGivenMaxSlewAngle(prev, options, 2000);
            testCase.verifyLessThanOrEqual(max(TaskingTest.slewAngles(prev, newAzEl)), ...
                options.maxSlewAngle * (1 + 1e-9));
        end
    end

    methods (Static)
        function angles = slewAngles(prevAzEl, newAzEl)
            u0 = convertRaDecToPosition([1; prevAzEl]);
            angles = zeros(1, size(newAzEl, 2));
            for k = 1:size(newAzEl, 2)
                u = convertRaDecToPosition([1; newAzEl(:, k)]);
                angles(k) = atan2(norm(cross(u0, u)), u0' * u);
            end
        end
    end

    methods (Test)  % regression tests for fixed bugs
        function testBodyOffsetZeroKeepsPointingDirection(testCase)
            % Fails if a sensor with zero body offset does not point along
            % the spacecraft pointing direction (regression test, earlier
            % df0e215: azimuth and elevation read from the wrong elements of
            % [r; ra; dec], so every FOV check uses a wrong direction).
            rng(5);
            for k = 1:20
                d = randn(3, 1);
                d = d / norm(d);
                testCase.verifyEqual(getCompletePointingDirection(d, [0; 0]), d, "AbsTol", 1e-12);
            end
        end

        function testVisibilityTestSeesTargetInFieldOfView(testCase)
            % Fails if fullObsTrgVisibilityTest misses the target in the
            % field of view or reports the one behind the observer (fails
            % through the wrong pointing elements).
            [OBS, TRG] = testCase.scene([0 0 1]);
            vis = fullObsTrgVisibilityTest(1, OBS, TRG, testCase.dirSun');
            testCase.verifyEqual(vis, [1 0]);
        end

        function testVisibilityMatrixMatchesTargetByTargetReference(testCase)
            % Fails if fullObsTrgVisibilityTest differs from testing every
            % observer-target pair with isTargetVisibleToObserver_FOV,
            % for optical and radar sensors.
            timeVec = 0:60:120;
            sensors = {getReducedSensorParameters(deg2rad(160)), getReducedSensorParameters(deg2rad(160), "radar", "tracking")};
            sun = repmat(testCase.dirSun', 3, 1);
            nSeen = 0;
            for c = 1:10
                rng(c);
                OBS = setConstellationSensors(propagateConstellation(timeVec, initializeWalkerConstellation()), sensors{1 + mod(c, 2)});
                OBS = setInitialPointingDirections(timeVec, OBS, [2*pi*rand; rand - 0.5]);
                TRG = repmat(struct("xMat", zeros(3, 6), "D_t", 1), 1, 120);
                for k = 1:120
                    TRG(k).xMat(2, 1:3) = 1.05*OBS(mod(k, 20) + 1).xMat(2, 1:3) + 300*randn(1, 3);
                    TRG(k).D_t = rand + 0.1;
                end
                expected = zeros(numel(OBS), 120);
                for i = 1:numel(OBS)
                    for k = 1:120
                        expected(i, k) = isTargetVisibleToObserver_FOV(TRG(k).xMat(2, 1:3)', OBS(i).xMat(2, 1:3)', ...
                            getPointingDirectionInECI(OBS(i), 2), testCase.dirSun, TRG(k).D_t, OBS(i).SensorParameters);
                    end
                end
                testCase.verifyEqual(fullObsTrgVisibilityTest(2, OBS, TRG, sun), expected);
                nSeen = nSeen + nnz(expected);
            end
            testCase.verifyGreaterThan(nSeen, 100, "too few visible targets for a meaningful comparison");
        end

        function testUnknownTaskingStrategyErrors(testCase)
            % Fails if a misspelt tasking strategy is accepted silently
            % (regression test: sensors keep their previous pointing).
            OBS.pointingMat = [0.6 0 0.8; 0 0 0];
            testCase.verifyError(@() taskSensors(2, OBS, "statc"), ?MException);
        end

        function testTaskingVisibilityCountRuns(testCase)
            % Fails if countTaskingVisibilityOverTargetPopulation does not
            % count the visible target (regression test: k used before the
            % target loop defines it, introduced upstream in df0e215).
            [OBS, TRG] = testCase.scene([0 0 1]);
            nObserved = countTaskingVisibilityOverTargetPopulation( ...
                1, OBS, TRG, [0 0], testCase.dirSun, getStandardGreedyOptions(1));
            testCase.verifyEqual(nObserved, 1);
        end

        function testVisibilityCountMatchesTargetByTargetReference(testCase)
            % Fails if the count, the weights or the tagged targets differ
            % from testing every target with isTargetVisibleToObserver_FOV,
            % with exact and uncertain target positions, optical and radar.
            timeVec = 0:60:120;
            base = initializeWalkerConstellation();
            sensors = {getReducedSensorParameters(deg2rad(160)), getReducedSensorParameters(deg2rad(160), "radar", "tracking")};
            nSeen = 0;
            for c = 1:40
                rng(c);
                OBS = setConstellationSensors(propagateConstellation(timeVec, base(mod(c, 20) + 1)), sensors{1 + mod(c, 2)});
                OBS = setInitialPointingDirections(timeVec, OBS, [2*pi*rand; rand - 0.5]);
                TRG = repmat(struct("xMat", zeros(3, 6), "D_t", 1), 1, 60);
                for k = 1:60
                    TRG(k).xMat(2, 1:3) = 1.05*OBS.xMat(2, 1:3) + 300*randn(1, 3);
                end
                options = getStandardGreedyOptions(mod(c, 3) == 0);
                options.valueOfPreviouslyObserved = 3;
                prev = rand(1, 60) > 0.5;
                rng(c + 100);
                [n, w, tagged, weights] = countTaskingVisibilityOverTargetPopulation(2, OBS, TRG, prev, testCase.dirSun, options);
                rng(c + 100);
                seen = false(1, 60);
                rObs = OBS.xMat(2, 1:3)';
                for k = 1:60
                    rTrg = TRG(k).xMat(2, 1:3)';
                    isUncertain = options.isTargetStateUncertain && mod(c, 2) == 0;
                    if isUncertain
                        rTrg = rTrg + randn(3, 1) * options.positionError;
                    end
                    seen(k) = ~(isUncertain && norm(rTrg - rObs) < options.positionError * OBS.SensorParameters.FOV) && ...
                        isTargetVisibleToObserver_FOV(rTrg, rObs, getPointingDirectionInECI(OBS, 2), testCase.dirSun, 1, OBS.SensorParameters);
                end
                expected = double(seen(seen));
                expected(prev(seen)) = 3;
                testCase.verifyEqual(n, nnz(seen));
                testCase.verifyEqual(w, sum(expected));
                testCase.verifyEqual(tagged(:), find(seen)');
                testCase.verifyEqual(weights(:), expected(:));
                nSeen = nSeen + n;
            end
            testCase.verifyGreaterThan(nSeen, 100, "too few visible targets for a meaningful comparison");
        end

        function testAnySensorOfAnObserverMakesTargetVisible(testCase)
            % Fails if, with two sensors on one observer, the target counts
            % as invisible because the last sensor does not see it (known
            % issue: the sensor loop overwrites instead of combining).
            [OBS, TRG] = testCase.scene([0 0 1]);
            blind = OBS.SensorParameters;
            blind.pointingDirBody = [pi; 0];
            OBS.SensorParameters = [OBS.SensorParameters, blind];
            vis = fullObsTrgVisibilityTest(1, OBS, TRG(1), testCase.dirSun');
            testCase.verifyEqual(vis, 1);
        end

        function testSlewSamplesWithinMaxAngleAtElevationBound(testCase)
            % Fails if a sample exceeds maxSlewAngle near an elevation bound
            % (regression test: clipped samples keep their azimuth step and
            % get a fixed elevation step of maxSlewAngle/2, up to ~12% over).
            rng(4);
            options = getStandardGreedyOptions();
            prev = [0.3; options.maxEl - 1e-4];
            [~, newAzEl] = sampleAzElGivenMaxSlewAngle(prev, options, 2000);
            testCase.verifyLessThanOrEqual(max(TaskingTest.slewAngles(prev, newAzEl)), ...
                options.maxSlewAngle * (1 + 1e-9));
        end

        function testMeanAzimuthHandlesWrapAround(testCase)
            % Fails if the mean azimuth of directions on both sides of +-pi
            % is not near pi (regression test: arithmetic mean of angles).
            OBS(1).pointingAzElMat = [pi - 0.1, 0];
            OBS(2).pointingAzElMat = [-pi + 0.1, 0];
            meanAz = extractAveragePointingDir(0, OBS);
            testCase.verifyEqual(abs(angle(exp(1i * meanAz))), pi, "AbsTol", 1e-9);
        end
    end
end
