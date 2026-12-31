classdef CoverageTest < matlab.unittest.TestCase
    % COVERAGETEST Tests for the visibility conditions and Monte Carlo helpers.
    %   Geometry: observer at 7000 km on the ECI x-axis, Sun along +x,
    %   target 300 km above the observer along +z (sunlit, 90 deg off the
    %   Sun, above the Earth limb), size 1 m.
    %
    %   Run: setupSpacefield; runtests("tests/coverage/CoverageTest.m")

    properties
        dirSun = [1; 0; 0]
        rObs = [7000; 0; 0]
        rTrg = [7000; 0; 300]
        SP
    end

    methods (TestClassSetup)
        function addLibraryToPath(testCase)
            setupSpacefield();
            testCase.SP = getReducedSensorParameters();
        end
    end

    methods (Test)
        function testDailyCoverageWithoutObservers(testCase)
            % Fails if removing every observer raises an error or gives a coverage other than 0.
            OBS = initializeWalkerConstellation();
            OBS(:) = [];
            [meanCoverage, varCoverage, coverageVec] = getDailyCoverage([0 60 120], OBS);
            testCase.verifyEqual([meanCoverage, varCoverage, coverageVec], zeros(1, 5));
        end

        function testEclipseIsCylindricalShadow(testCase)
            % Fails if points behind the Earth inside or outside the shadow
            % cylinder, or on the day side, are classified wrongly.
            testCase.verifyTrue(isEclipsed([-7000; 0; 0], testCase.dirSun));
            testCase.verifyFalse(isEclipsed([7000; 0; 0], testCase.dirSun));
            testCase.verifyFalse(isEclipsed([-7000; 7000; 0], testCase.dirSun));
        end

        function testHorizon(testCase)
            % Fails if a target behind the Earth is visible, or targets at
            % zenith or just off the observer are not.
            a = testCase.SP.alpha_e; R = testCase.SP.R_H;
            testCase.verifyFalse(isAboveTheHorizon(testCase.rObs, [-7000; 0; 0], a, R));
            testCase.verifyTrue(isAboveTheHorizon(testCase.rObs, [8000; 0; 0], a, R));
            testCase.verifyTrue(isAboveTheHorizon(testCase.rObs, testCase.rTrg, a, R));
        end

        function testWithinFov(testCase)
            % Fails if the cone test misclassifies a target on or 45 deg off the boresight.
            testCase.verifyTrue(isWithinFOV(testCase.rTrg, testCase.rObs, [0; 0; 1], 0.01));
            testCase.verifyFalse(isWithinFOV([7000; 300; 300], testCase.rObs, [0; 0; 1], deg2rad(40)));
        end

        function testSunExclusion(testCase)
            % Fails if looking at the Sun is allowed, looking 90 deg away is
            % not, or an eclipsed observer is blinded.
            testCase.verifyFalse(logical(isSunExcluded(testCase.rObs, [7300; 0; 0], testCase.dirSun, deg2rad(15))));
            testCase.verifyTrue(logical(isSunExcluded(testCase.rObs, testCase.rTrg, testCase.dirSun, deg2rad(15))));
            testCase.verifyTrue(logical(isSunExcluded([-7000; 0; 0], [-6000; 0; 0], testCase.dirSun, deg2rad(15))));
        end

        function testScatteringThreshold(testCase)
            % Fails if a 1 m target at 300 km is too faint or a 1 mm one is
            % bright enough for V_lim = 14.6.
            testCase.verifyFalse(isScatteringWeak(testCase.rObs, testCase.rTrg, testCase.dirSun, 1, testCase.SP));
            testCase.verifyTrue(isScatteringWeak(testCase.rObs, testCase.rTrg, testCase.dirSun, 1e-3, testCase.SP));
        end

        function testUnknownSensorTypeErrors(testCase)
            % Regression test. Fails if no error is raised.
            SP = testCase.SP;
            SP.sensorType = "lidar";
            testCase.verifyError(@() isScatteringWeak(testCase.rObs, testCase.rTrg, testCase.dirSun, 1, SP), ...
                "spacefield:coverage:unknownSensorType");
        end

        function testCountsFieldOfViewAndRegard(testCase)
            % Regression test (countVisibilityFOV always failed).
            % Two observers at the same place, one pointing at the target
            % and one away: the FOV count is 1 and the FOR count is 2.
            rObsMat = [testCase.rObs'; testCase.rObs'];
            pointing = [0 0 1; 0 0 -1];
            testCase.verifyEqual(countVisibilityFOV(testCase.rTrg, rObsMat, pointing, testCase.dirSun, 1, testCase.SP), 1);
            testCase.verifyEqual(countVisibilityFOR(testCase.rTrg, rObsMat, testCase.dirSun, 1, testCase.SP), 2);
        end

        function testConstellationNFoldVisibility(testCase)
            % Regression test (the FOV version always failed).
            % Fails if n-fold visibility is wrong with the two observers above.
            rObsMat = [testCase.rObs'; testCase.rObs'];
            pointing = [0 0 1; 0 0 -1];
            r = testCase.rTrg; s = testCase.dirSun; SP = testCase.SP;
            testCase.verifyEqual(isTargetVisibleToConstellation_FOV(r, rObsMat, pointing, s, 1, 1, SP), 1);
            testCase.verifyEqual(isTargetVisibleToConstellation_FOV(r, rObsMat, pointing, s, 1, 2, SP), 0);
            testCase.verifyEqual(isTargetVisibleToConstellation_FOR(r, rObsMat, s, 1, 2, SP), 1);
            testCase.verifyEqual(isTargetVisibleToConstellation_FOR(r, rObsMat, s, 1, 3, SP), 0);
        end

        function testVisibilityMatrixMatchesScalarReference(testCase)
            % Fails if the array version differs from the scalar
            % isTargetVisibleToObserver_FOR for any target-observer pair,
            % for optical and radar sensors, sampled and fixed sizes.
            rng(5);
            rTrg = initializeSampleShell(struct("R_1", 6600, "R_2", 8400, "N", 3000));
            sizes = 10.^(-2 + 2*rand(3000, 1));
            OBS = initializeWalkerConstellation();
            rObs = getConstellationPositionMatrix(OBS);
            dirSun = [0.6; 0.8; 0];
            GND = initializeGroundNetwork([0 0; 1 0.5; -2 -0.3], getStandardRadar());
            rGnd = getConstellationPositionMatrix(GND);
            cases = {rObs, testCase.SP, sizes; rObs, testCase.SP, 0.5; rGnd, getStandardRadar(), sizes};
            for c = 1:size(cases, 1)
                [rO, SP, D] = cases{c, :};
                V = computeVisibilityMatrixFOR(rTrg, rO, dirSun, D, SP);
                Vref = false(size(V));
                for i = 1:size(rTrg, 1)
                    Di = D(min(i, numel(D)));
                    for k = 1:size(rO, 1)
                        Vref(i, k) = isTargetVisibleToObserver_FOR(rTrg(i, :)', rO(k, :)', dirSun, Di, SP);
                    end
                end
                testCase.verifyEqual(V, Vref, sprintf("case %d", c));
                testCase.verifyGreaterThan(nnz(V), 0, sprintf("case %d has no visible pair", c));
            end
        end

        function testMonteCarloMean(testCase)
            % Fails if integrateMonteCarlo is not the sample mean.
            testCase.verifyEqual(integrateMonteCarlo([1; 2; 3], @(x) x), 2, "AbsTol", 1e-15);
            testCase.verifyEqual(integrateMonteCarlo(rand(10, 3), @(x) 4), 4, "AbsTol", 1e-15);
        end

        function testSampleShellIsUniformInVolume(testCase)
            % Regression test (function name differed from the file).
            % Fails if points leave the shell or the median radius is not
            % that of a volume-uniform sample, ((1 + 8)/2)^(1/3).
            rng(2);
            r = initializeSampleShell(struct("R_1", 1, "R_2", 2, "N", 4000));
            rNorm = vecnorm(r, 2, 2);
            testCase.verifySize(r, [4000, 3]);
            testCase.verifyTrue(all(rNorm >= 1 & rNorm <= 2));
            testCase.verifyEqual(median(rNorm), 4.5^(1/3), "AbsTol", 0.02);
            r2 = initializeSampleShell(struct("R_1", 0, "R_2", 1, "N", 10, "dim", "2D"));
            testCase.verifySize(r2, [10, 2]);
        end
    end
end
