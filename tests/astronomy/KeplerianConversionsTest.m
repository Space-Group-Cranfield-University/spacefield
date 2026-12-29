classdef KeplerianConversionsTest < matlab.unittest.TestCase
% Tests the Keplerian/Cartesian state conversions and the anomaly
% conversions in astronomy/.
%
% Run from the spacefield root folder:
%   setupSpacefield; runtests("tests/astronomy/KeplerianConversionsTest.m")
% or run the whole suite with "buildtool test".
%
% Reference values: Vallado, Fundamentals of Astrodynamics and
% Applications, 4th ed., Example 2-5 (RV2COE). Physics invariants (energy,
% angular momentum, conic equation) give checks independent of the book.

    properties (Constant)
        % Gravitational parameter used in the Vallado example [km^3/s^2]
        MU_VALLADO_KM3_S2 = 398600.4418
        % Gravitational parameter used by the library [km^3/s^2]
        MU_LIBRARY_KM3_S2 = 398600.5
    end

    methods (TestClassSetup)
        function addLibraryToPath(~)
            setupSpacefield();
        end
    end

    methods (Test)
        function testCartToKepMatchesValladoExample(testCase)
            % Checks convertCartToKep against Vallado Example 2-5.
            % Fails if an element is computed with the wrong formula,
            % quadrant or unit (book values given to 3-5 digits).
            r_km = [6524.834; 6862.875; 6448.296];
            v_km_s = [4.901327; 5.533756; -1.976341];

            kep = convertCartToKep([r_km; v_km_s], testCase.MU_VALLADO_KM3_S2);

            testCase.verifyEqual(kep(1), 36127.343, "AbsTol", 0.5, "a [km]");
            testCase.verifyEqual(kep(2), 0.832853, "AbsTol", 1e-5, "e");
            testCase.verifyEqual(rad2deg(kep(3)), 87.870, "AbsTol", 0.01, "i [deg]");
            testCase.verifyEqual(rad2deg(kep(4)), 227.89, "AbsTol", 0.02, "RAAN [deg]");
            testCase.verifyEqual(rad2deg(kep(5)), 53.38, "AbsTol", 0.02, "AoP [deg]");
            testCase.verifyEqual(rad2deg(kep(6)), 92.335, "AbsTol", 0.01, "true anomaly [deg]");
        end

        function testKepToCartToKepRoundTrip(testCase)
            % Checks that convertCartToKep inverts convertKepToCart for
            % non-singular orbits (0 < e < 1, i away from 0 and 180 deg).
            % Fails if the two conversions use inconsistent rotation
            % conventions or anomaly quadrants.
            mu_km3_s2 = testCase.MU_LIBRARY_KM3_S2;
            kepCases = [ ...
                7000,  0.01, deg2rad(51.6), deg2rad(10),  deg2rad(20),  deg2rad(30); ...
                12000, 0.30, deg2rad(98.0), deg2rad(200), deg2rad(300), deg2rad(250); ...
                26000, 0.70, deg2rad(63.4), deg2rad(350), deg2rad(270), deg2rad(5); ...
                8000,  0.10, deg2rad(150),  deg2rad(90),  deg2rad(45),  deg2rad(180.5)]';

            for k = 1:size(kepCases, 2)
                kepIn = kepCases(:, k);
                kepOut = convertCartToKep(convertKepToCart(kepIn, mu_km3_s2), mu_km3_s2);
                testCase.verifyEqual(kepOut(1:2), kepIn(1:2), "RelTol", 1e-10, ...
                    sprintf("case %d: a, e", k));
                testCase.verifyEqual(wrapAngle(kepOut(3:6) - kepIn(3:6)), zeros(4, 1), ...
                    "AbsTol", 1e-9, sprintf("case %d: angles [rad]", k));
            end
        end

        function testKepToCartSatisfiesOrbitInvariants(testCase)
            % Checks convertKepToCart against two-body invariants: conic
            % equation for |r|, vis-viva energy, angular momentum magnitude
            % and direction. Fails if position or velocity is wrong even
            % when the round trip is self-consistent.
            mu_km3_s2 = testCase.MU_LIBRARY_KM3_S2;
            a_km = 15000; e = 0.4; inc_rad = deg2rad(40);
            raan_rad = deg2rad(120); aop_rad = deg2rad(60); nu_rad = deg2rad(135);

            state = convertKepToCart([a_km e inc_rad raan_rad aop_rad nu_rad]', mu_km3_s2);
            r_km = state(1:3); v_km_s = state(4:6);
            p_km = a_km * (1 - e^2);
            h_km2_s = cross(r_km, v_km_s);
            expectedNormal = [sin(inc_rad)*sin(raan_rad); -sin(inc_rad)*cos(raan_rad); cos(inc_rad)];

            testCase.verifyEqual(norm(r_km), p_km / (1 + e*cos(nu_rad)), "RelTol", 1e-12, "conic |r|");
            testCase.verifyEqual(norm(v_km_s)^2/2 - mu_km3_s2/norm(r_km), -mu_km3_s2/(2*a_km), ...
                "RelTol", 1e-12, "specific energy");
            testCase.verifyEqual(norm(h_km2_s), sqrt(mu_km3_s2 * p_km), "RelTol", 1e-12, "|h|");
            testCase.verifyEqual(h_km2_s / norm(h_km2_s), expectedNormal, "AbsTol", 1e-12, "h direction");
        end

        function testCircularOrbitAnomaliesCoincide(testCase)
            % Checks that for e = 0 the true, eccentric and mean anomalies
            % are equal. Fails if a conversion adds an offset or scale.
            anomalies_rad = deg2rad([10, 100, 170]);
            testCase.verifyEqual(convert_anomaly_v2E(anomalies_rad, 0), anomalies_rad, "AbsTol", 1e-14);
            testCase.verifyEqual(convert_anomaly_E2M(anomalies_rad, 0), anomalies_rad, "AbsTol", 1e-14);
        end

        function testCamelCaseAnomalyFunctionsMatchSnakeCase(testCase)
            % Checks that the duplicated camelCase anomaly functions give
            % the same results as the snake_case ones used by the library.
            % Fails if the two copies have diverged.
            e = 0.3;
            angles_rad = deg2rad([20, 160, 250]);
            testCase.verifyEqual(convertAnomalyE2v(angles_rad, e), convert_anomaly_E2v(angles_rad, e), "AbsTol", 1e-14);
            for M_rad = angles_rad
                testCase.verifyEqual(convertAnomalyM2E(M_rad, e), convert_anomaly_M2E(M_rad, e), "AbsTol", 1e-12);
                testCase.verifyEqual(convertAnomalyM2v(M_rad, e), convert_anomaly_M2v(M_rad, e), "AbsTol", 1e-12);
            end
        end

        function testKeplerEquationResidualIsSmall(testCase)
            % Regression test (fsolve left residuals up to ~1e-6
            % rad). Checks that convert_anomaly_M2E solves Kepler's
            % equation E - e*sin(E) = M to 1e-13 rad over M in [0, 2*pi)
            % and e up to 0.99. Fails if the solver stops early or diverges.
            meanAnomalies_rad = linspace(0, 2*pi, 37);
            meanAnomalies_rad(end) = [];
            for e = [0, 0.1, 0.5, 0.9, 0.99]
                E_rad = convert_anomaly_M2E(meanAnomalies_rad, e);
                testCase.verifyEqual(E_rad - e*sin(E_rad), meanAnomalies_rad, "AbsTol", 1e-13, ...
                    sprintf("e = %.2f", e));
            end
        end

        function testKeplerSolverHandlesAnyRevolution(testCase)
            % Checks that negative mean anomalies and mean anomalies beyond
            % one revolution (as produced by propagation) are solved, with
            % E - M keeping the input's revolution count. Fails if the
            % reduction to [0, 2*pi) loses or adds a revolution.
            e = 0.7;
            meanAnomalies_rad = [-7.5, -0.1, 6.5, 40.0];
            E_rad = convert_anomaly_M2E(meanAnomalies_rad, e);
            testCase.verifyEqual(E_rad - e*sin(E_rad), meanAnomalies_rad, "AbsTol", 1e-12);
            testCase.verifyLessThan(abs(E_rad - meanAnomalies_rad), pi, "E within pi of M");
        end

        function testKeplerSolverRejectsHyperbolicEccentricity(testCase)
            % Checks that e >= 1 is rejected instead of iterating on an
            % equation that does not apply. Fails if no error is raised.
            testCase.verifyError(@() convert_anomaly_M2E(1.0, 1.2), ?MException);
        end

        function testTrueMeanTrueRoundTrip(testCase)
            % Regression test (round-trip errors up to ~3e-4 rad at
            % e = 0.9). Checks that convert_anomaly_M2v inverts
            % convert_anomaly_v2M (modulo 2*pi). Fails if a half-angle
            % formula, a quadrant or the Kepler solver is wrong.
            for e = [0.05, 0.5, 0.9]
                for nu_rad = deg2rad([1, 45, 90, 179, 181, 270, 359])
                    nuBack_rad = convert_anomaly_M2v(convert_anomaly_v2M(nu_rad, e), e);
                    testCase.verifyEqual(wrapAngle(nuBack_rad - nu_rad), 0, "AbsTol", 1e-11, ...
                        sprintf("e = %.2f, nu = %.0f deg", e, rad2deg(nu_rad)));
                end
            end
        end
    end

    methods (Test, TestTags = {'KnownBug'})
        function testCartToKepErrorsOnZeroRadius(testCase)
            % Known bug: a zero position vector prints a message and
            % returns zeros instead of raising an error.
            % Fails if convertCartToKep returns silently.
            testCase.verifyError(@() convertCartToKep(zeros(6, 1)), ?MException);
        end

        function testCartToKepWrapsAopForEquatorialOrbit(testCase)
            % Known bug: for equatorial orbits the argument of perigee
            % is computed as longitude minus true anomaly without wrapping.
            % Fails if the returned AoP is outside [0, 2*pi).
            mu_km3_s2 = testCase.MU_LIBRARY_KM3_S2;
            kepIn = [10000, 0.1, 0, 0, deg2rad(30), deg2rad(350)]';
            kepOut = convertCartToKep(convertKepToCart(kepIn, mu_km3_s2), mu_km3_s2);
            testCase.verifyGreaterThanOrEqual(kepOut(5), 0, "AoP must be >= 0");
            testCase.verifyLessThan(kepOut(5), 2*pi, "AoP must be < 2*pi");
            testCase.verifyEqual(kepOut(5), deg2rad(30), "AbsTol", 1e-9, "AoP value");
        end
    end
end

function wrapped_rad = wrapAngle(angle_rad)
% Wrap angles to (-pi, pi] so differences across 0/2*pi compare correctly.
    wrapped_rad = atan2(sin(angle_rad), cos(angle_rad));
end
