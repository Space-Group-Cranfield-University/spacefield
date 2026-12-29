classdef AstronomyUtilitiesTest < matlab.unittest.TestCase
    % ASTRONOMYUTILITIESTEST Tests for constants, mean motion, period and
    % initializeSingleTarget.
    %   References: IERS / WGS-84 values, the geostationary period
    %   (one sidereal day, 86164.1 s), the relation n T = 2 pi.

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
        function testConstantsMatchReferenceValues(testCase)
            % Fails if a constant drifts from its reference value beyond the
            % rounding used in the library (relative tolerances).
            C = testCase.C;
            testCase.verifyEqual(C.MU_E, 398600.4418, "RelTol", 1e-6);
            testCase.verifyEqual(C.J2, 1.0826e-3, "RelTol", 1e-3);
            testCase.verifyEqual(C.R_E_NORAD, 6378.137, "RelTol", 1e-6);
            testCase.verifyEqual(C.OM_E, 7.2921159e-5, "RelTol", 1e-4);
            testCase.verifyEqual(C.OM_S, 2*pi / (365.25 * 86400), "RelTol", 1e-4);
            testCase.verifyEqual(rad2deg(C.ECL), 23.44, "AbsTol", 0.05);
            testCase.verifyEqual(initialiseAstronomicalConstants(), C);
        end

        function testMeanMotionAndPeriodAreConsistent(testCase)
            % Fails if n T differs from 2 pi or if the Keplerian-vector input
            % of getMeanMotion differs from the scalar input.
            a_km = 7000;
            n = getMeanMotion(a_km, testCase.C.MU_E);
            T = computeOrbitalPeriod(a_km, testCase.C.MU_E);
            testCase.verifyEqual(n * T, 2*pi, "RelTol", 1e-14);
            testCase.verifyEqual(getMeanMotion([a_km; 0.1; 1; 2; 3; 4], testCase.C.MU_E), n);
        end

        function testGeostationaryPeriodIsSiderealDay(testCase)
            % Fails if the period at the geostationary radius is not one
            % sidereal day (86164.1 s) within 1 s.
            testCase.verifyEqual(computeOrbitalPeriod(42164.17), 86164.1, "AbsTol", 1);
        end

        function testSingleTargetStateMatchesElements(testCase)
            % Fails if the target structure fields or initial state do not
            % match the elements given.
            kep = [7171; 0.001; deg2rad(98); 4.0857; 5.4208; 6.1164];
            TRG = initializeSingleTarget(kep, 0.7);
            testCase.verifyEqual([TRG.a; TRG.e; TRG.in; TRG.raan; TRG.aop; TRG.v], kep);
            testCase.verifyEqual(TRG.x0, convertKepToCart(kep, testCase.C.MU_E));
            testCase.verifyEqual(TRG.D_t, 0.7);
        end
    end

    methods (Test, TestTags = {'KnownBug'})
        function testPeriodAcceptsVectorInput(testCase)
            % Fails if computeOrbitalPeriod does not work elementwise on a
            % vector of semi-major axes (known issue: uses a^1.5).
            a_km = [7000, 8000];
            expected = arrayfun(@(a) computeOrbitalPeriod(a), a_km);
            testCase.verifyEqual(computeOrbitalPeriod(a_km), expected, "RelTol", 1e-14);
        end
    end
end
