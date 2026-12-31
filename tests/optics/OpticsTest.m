classdef OpticsTest < matlab.unittest.TestCase
    % OPTICSTEST Tests for the photometric model, SNR chain and camera generators.
    %
    %   Run: setupSpacefield; runtests("tests/optics/OpticsTest.m")

    properties
        C
    end

    methods (TestClassSetup)
        function addLibraryToPath(testCase)
            setupSpacefield();
            testCase.C = initializeAstronomicalConstants();
        end
    end

    methods (Test)
        function testPhaseFunctionConservesEnergy(testCase)
            % Regression test. Fails if the light reflected over all
            % directions is not the albedo times the incident light, for
            % specular, mixed and diffuse spheres.
            for k_m = [0 0.25 1]
                data = struct("rho_B", 0.2, "k_m", k_m);
                reflected = integral(@(a) computeMixedPhaseFunction(a, data) .* 2*pi .* sin(a), 0, pi);
                testCase.verifyEqual(reflected, 0.2, "RelTol", 1e-8);
            end
        end

        function testMagnitudeFollowsInverseSquareLaw(testCase)
            % Fails if doubling the range does not add 5 log10(2) magnitudes.
            V1 = computeApparentMagnitude(1e6, 1, 0.3);
            V2 = computeApparentMagnitude(2e6, 1, 0.3);
            testCase.verifyEqual(V2 - V1, 5*log10(2), "AbsTol", 1e-12);
        end

        function testPhaseFunctionMatchesDocumentedEquation(testCase)
            % Fails if the phase function differs from the equation in its help
            % text at alpha = 0 and pi.
            T = getStandardTargetReflectivityData();
            expected0 = T.rho_B * (T.k_m * 2/(3*pi) + (1 - T.k_m)/(4*pi));
            testCase.verifyEqual(computeMixedPhaseFunction(0), expected0, "RelTol", 1e-14);
            testCase.verifyEqual(computeMixedPhaseFunction(pi), T.rho_B * (1 - T.k_m)/(4*pi), "AbsTol", 1e-15);
        end

        function testMagnitudeAndReceivedPowerAreConsistent(testCase)
            % Fails if magnitude and received power disagree: both scale
            % with A_t Phi / deltaR^2, so P2/P1 = 10^(-0.4 (V2 - V1)).
            P1 = computeTransmittedPower(1, 1e6, 0.5);
            P2 = computeTransmittedPower(0.01, 3e5, 1.2);
            dV = computeApparentMagnitude(3e5, 0.01, 1.2) - computeApparentMagnitude(1e6, 1, 0.5);
            testCase.verifyEqual(P2 / P1, 10^(-0.4 * dV), "RelTol", 1e-12);
        end

        function testSignalIsPhotonCountTimesQuantumEfficiency(testCase)
            % Fails if S differs from P tau Q / (h nu).
            S = computeOpticalSignal(1e-15, 0.1, 0.5, testCase.C);
            expected = 1e-15 * 0.1 * 0.5 / (testCase.C.H_PLANCK * testCase.C.NI_VISIBLE);
            testCase.verifyEqual(S, expected, "RelTol", 1e-14);
        end

        function testStreakSizeWithDefaults(testCase)
            % Covers the default-constants path.
            % Fails if the streak size differs from f v tau / (p deltaR)
            % and the Airy disc diameter 2.44 lambda F / p.
            [L, W] = estimateStreakLengthWidth(1e6, 7e3, 0.1);
            cam = getStandardCamera();
            testCase.verifyEqual(L, ceil(cam.f * 7e3 * 0.1 / (cam.pixel_size * 1e6)));
            testCase.verifyEqual(W, ceil(2.44 * testCase.C.LAMBDA_VISIBLE * cam.F / cam.pixel_size));
        end

        function testLimitingMagnitudeAcceptsSampleCountOnly(testCase)
            % Regression test (N without N_s failed).
            % Fails if the result is not repeatable for a fixed seed or
            % N_s > N is accepted.
            testCase.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture("spacefield:optics:longStreak"));
            cam = getStandardCamera();
            rng(1); V1 = estimateLimitingMagnitude(cam, 0.1, 10, 300);
            rng(1); V2 = estimateLimitingMagnitude(cam, 0.1, 10, 300);
            testCase.verifyEqual(V1, V2);
            testCase.verifyTrue(isfinite(V1));
            testCase.verifyError(@() estimateLimitingMagnitude(cam, 0.1, 10, 5, 10), ...
                "spacefield:optics:tooManySubsamples");
        end

        function testRaDecOnAxes(testCase)
            % Regression test (y = 0 gave ra = pi for +x).
            % Fails if ra is not in [0, 2 pi) with the right quadrant.
            testCase.verifyEqual(getRaDecFromECI([1; 0; 0]), [0; 0], "AbsTol", 1e-15);
            testCase.verifyEqual(getRaDecFromECI([-1; 0; 0]), [pi; 0], "AbsTol", 1e-15);
            testCase.verifyEqual(getRaDecFromECI([0; -2; 0]), [3*pi/2; 0], "AbsTol", 1e-15);
            testCase.verifyEqual(getRaDecFromECI([0; 0; 5]), [0; pi/2], "AbsTol", 1e-15);
        end

        function testSquareToConicalFovPreservesSolidAngle(testCase)
            % Fails if pi (FOV_eq/2)^2 differs from FOV^2.
            FOV = deg2rad(2);
            FOV_eq = getSquareToConicalFOV(FOV);
            testCase.verifyEqual(pi * (FOV_eq / 2)^2, FOV^2, "RelTol", 1e-14);
        end

        function testRadarWithoutTypeErrors(testCase)
            % Regression test. Fails if no error is raised.
            testCase.verifyError(@() getReducedSensorParameters(0.1, "radar"), ...
                "spacefield:optics:missingRadarType");
        end

        function testCameraFieldOfViewFromGeometry(testCase)
            % Fails if a camera generator breaks FOV = 2 atan(b / (2 f)).
            cams = {getStandardCamera(), getStarTracker(), getStarTracker("Filho"), ...
                getSpaceBasedSSTsensor(), getSpaceBasedSSTsensor("Sapphire")};
            for k = 1:numel(cams)
                c = cams{k};
                testCase.verifyEqual(c.FOV, 2 * atan(c.b ./ (2 * c.f)), "RelTol", 1e-12);
            end
        end
    end
end
