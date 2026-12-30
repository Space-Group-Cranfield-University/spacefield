classdef RadarTest < matlab.unittest.TestCase
    % RADARTEST Tests for the radar equations, accuracies, measurements and ground sites.
    %
    %   Run: setupSpacefield; runtests("tests/radar/RadarTest.m")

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
        function testRadarSnrUsesCallerParameters(testCase)
            % Regression test (three-argument calls used the
            % standard tracking radar). Fails if a fence radar passed in is
            % ignored.
            RP = getStandardRadar("fence");
            expected = computeFenceRadarSNR(RP.deltaT, 2e6, 0.1, RP, testCase.C);
            testCase.assumeLessThan(expected, RP.maxSNR);
            testCase.verifyEqual(computeRadarSNR(2e6, 0.1, RP), expected, "AbsTol", 1e-12);
            testCase.verifyNotEqual(computeRadarSNR(2e6, 0.1, RP), computeRadarSNR(2e6, 0.1));
        end

        function testTrackingSnrFallsWithRangeToTheFourth(testCase)
            % Fails if doubling the range does not lower the SNR by 40 log10(2) dB.
            RP = getStandardRadar("tracking");
            s1 = computeTrackingRadarSNR(1, 1e6, 0.01, RP, testCase.C);
            s2 = computeTrackingRadarSNR(1, 2e6, 0.01, RP, testCase.C);
            testCase.verifyEqual(s1 - s2, 40*log10(2), "AbsTol", 1e-10);
        end

        function testSnrIsCapped(testCase)
            % Fails if a very close large target exceeds maxSNR.
            RP = getStandardRadar();
            testCase.verifyEqual(computeRadarSNR(1e4, 10, RP), RP.maxSNR);
        end

        function testRadarAccuracyUsesCallerParameters(testCase)
            % Regression test (two-argument calls used the standard
            % tracking radar). Fails if the fence radar bandwidth is not
            % used in the range accuracy.
            RP = getStandardRadar("fence");
            sigma_r = getRadarAccuracy(20, RP);
            expected = sqrt(2) * testCase.C.C / (2 * RP.B_r) / sqrt(100) + RP.bias(1);
            testCase.verifyEqual(sigma_r, expected, "RelTol", 1e-12);
        end

        function testUnknownRadarTypeErrors(testCase)
            % Regression test. Fails if no error is raised.
            testCase.verifyError(@() getStandardRadar("phased"), "spacefield:radar:unknownRadarType");
            RP = getStandardRadar();
            RP.radarType = "phased";
            testCase.verifyError(@() computeRadarSNR(1e6, 1, RP), "spacefield:radar:unknownRadarType");
            testCase.verifyError(@() getRadarAccuracy(10, RP), "spacefield:radar:unknownRadarType");
        end

        function testMeasurementRangeAndRangeRate(testCase)
            % Fails if range or range rate are not |dr| and dr.dv/|dr|, or
            % the Doppler flag does not change the measurement size.
            xObs = [7000; 0; 0; 0; 7.5; 0];
            xTrg = [7000; 300; 400; 0.1; 7.5; 0.2];
            RP = getStandardRadar();
            RP.isDoppler = 1;
            y = getRadarMeasurement(xTrg, xObs, RP);
            testCase.verifyEqual(y(1), 500, "AbsTol", 1e-12);
            testCase.verifyEqual(y(2), ([0 300 400] * [0.1; 0; 0.2]) / 500, "AbsTol", 1e-15);
            RP.isDoppler = 0;
            testCase.verifySize(getRadarMeasurement(xTrg, xObs, RP), [3, 1]);
        end

        function testGroundSiteOnSurfaceRotatingWithEarth(testCase)
            % Fails if a site is not at R_E or does not move at omega_E R cos(lat).
            [GND, rMat] = initializeGroundNetwork([0, 0; pi/2, pi/3], getStandardRadar());
            testCase.verifyEqual(vecnorm(rMat, 2, 2), testCase.C.R_E * [1; 1], "RelTol", 1e-14);
            testCase.verifyEqual(norm(GND(2).v0), testCase.C.OM_E * testCase.C.R_E * cos(pi/3), "RelTol", 1e-12);
        end
    end
end
