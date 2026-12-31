classdef PropagatorTest < matlab.unittest.TestCase
    % PROPAGATORTEST Tests for stepKeplerian, propagateConstellation,
    % propagateGroundNetwork and propagateDirSun.
    %   References: ode45 two-body integration, orbit invariants, the
    %   apparent Sun declination at the solstices.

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
        function testStepJ2MatchesNumericalIntegration(testCase)
            % Fails if 180 steps of 30 s with J2 differ from a tight ode45
            % integration of the same force model by more than 3 m, for two
            % states given together.
            C = initializeAstronomicalConstants();
            x0 = [convertKepToCart([6771; 1e-3; 0.9; 0.3; 0.2; 0.1], C.MU_E), convertKepToCart([7671; 1e-2; 1.7; 2; 1; 3], C.MU_E)];
            x = x0;
            for k = 1:180
                x = stepJ2(x, 30, C);
            end
            acceleration = buildAccelerationModel(struct("Model", "J2"), C);
            for k = 1:2
                [~, reference] = ode45(@(~, s) [s(4:6); acceleration(s)], [0 5400], x0(:, k), odeset("RelTol", 1e-12, "AbsTol", 1e-12));
                testCase.verifyLessThan(norm(x(1:3, k) - reference(end, 1:3)'), 3e-3); % 1.6 m at 400 km altitude
            end
        end

        function testPropagateKeplerianMatchesOde45(testCase)
            % Fails if the analytic propagation differs from numerical two-body integration.
            mu = testCase.C.MU_E;
            x0 = convertKepToCart([9000; 0.3; deg2rad(40); 1.0; 2.0; 0.5], mu);
            dt_s = 2500;
            options = odeset("RelTol", 1e-12, "AbsTol", 1e-12);
            [~, X] = ode45(@(~, x) [x(4:6); -mu / norm(x(1:3))^3 * x(1:3)], [0, dt_s], x0, options);
            xNext = stepKeplerian(x0, dt_s, mu);
            testCase.verifyEqual(xNext(1:3), X(end, 1:3)', "AbsTol", 1e-6);
            testCase.verifyEqual(xNext(4:6), X(end, 4:6)', "AbsTol", 1e-9);
        end

        function testPropagateKeplerianFullPeriodAndBackwards(testCase)

            % Fails if one period does not return the initial state or backward steps do not invert forward ones.
            mu = testCase.C.MU_E;
            kep = [7171; 0.001; deg2rad(98); 4.0857; 5.4208; 6.1164];
            x0 = convertKepToCart(kep, mu);
            T = computeOrbitalPeriod(kep(1), mu);
            testCase.verifyEqual(stepKeplerian(x0, T, mu), x0, "RelTol", 1e-9);
            xBack = stepKeplerian(stepKeplerian(x0, 1234, mu), -1234, mu);
            testCase.verifyEqual(xBack, x0, "RelTol", 1e-9);
        end

        function testConstellationKeplerianMatchesPropagateKeplerian(testCase)

            % Fails if the circular-orbit shortcut differs from full Keplerian propagation.
            mu = testCase.C.MU_E;
            sat.kep = [7000; 0; deg2rad(53); 0.3; 0; 1.2];
            sat.T = computeOrbitalPeriod(sat.kep(1), mu);
            timeVec = [0, 600, 3000];
            sat = propagateConstellation(timeVec, sat, false);
            x0 = convertKepToCart(sat.kep, mu);
            for k = 1:numel(timeVec)
                testCase.verifyEqual(sat.xMat(k, :)', stepKeplerian(x0, timeVec(k), mu), "AbsTol", 1e-6);
            end
        end

        function testGroundSiteRotatesWithEarth(testCase)

            % Fails if ground sites do not move on a circle of constant z at omega_E x r.
            GND.r0_ECEF = [4000; 2000; 4500];
            GND.t_0 = 0;
            timeVec = 0:3600:86400;
            GND = propagateGroundNetwork(timeVec, GND);
            r = GND.xMat(:, 1:3); v = GND.xMat(:, 4:6);
            testCase.verifyEqual(vecnorm(r, 2, 2), norm(GND.r0_ECEF) * ones(numel(timeVec), 1), "RelTol", 1e-14);
            testCase.verifyEqual(r(:, 3), GND.r0_ECEF(3) * ones(numel(timeVec), 1), "AbsTol", 1e-9);
            testCase.verifyEqual(v, cross(repmat([0 0 testCase.C.OM_E], numel(timeVec), 1), r, 2), "AbsTol", 1e-12);
        end

        function testSunDirectionIsUnitAndAnnual(testCase)

            % Fails if Sun directions are not unit, not periodic over one year, or exceed the obliquity.
            year_s = 2*pi / testCase.C.OM_S;
            d = propagateDirSun(linspace(0, year_s, 9), [-1; 0; 0]);
            testCase.verifyEqual(vecnorm(d, 2, 2), ones(9, 1), "RelTol", 1e-14);
            testCase.verifyEqual(d(end, :), d(1, :), "AbsTol", 1e-12);
            testCase.verifyEqual(max(abs(asind(d(:, 3)))), 23.4, "AbsTol", 1e-9);
        end
    end

    methods (Test)
        function testConstellationJ2RaanPrecesses(testCase)

            % Fails if RAAN does not drift by the J2 secular rate times elapsed time.
            % Regression test (fixed 2026-12-29): RAAN must drift by getRaanRateJ2 * t.
            sat.kep = [7000; 0; deg2rad(98); 0; 0; 0];
            sat.a = 7000; sat.in = sat.kep(3);
            sat.T = computeOrbitalPeriod(7000, testCase.C.MU_E);
            t_s = 0:600:(30 * 86400);
            sat = propagateConstellation(t_s, sat, true);
            h = cross(sat.xMat(end, 1:3), sat.xMat(end, 4:6));
            expected_deg = rad2deg(getRaanRateJ2(sat.kep, testCase.C) * t_s(end));
            testCase.verifyEqual(atan2d(h(1), -h(2)), expected_deg, "AbsTol", 0.01);
        end

        function testConstellationUsesGivenConstants(testCase)

            % Fails if a CONST passed in is not used.
            % Regression test (fixed 2026-12-29).
            C = testCase.C; C.MU_E = 2 * C.MU_E;
            sat.kep = [7000; 0; 0.5; 0; 0; 0];
            sat.T = computeOrbitalPeriod(7000, C.MU_E);
            sat = propagateConstellation(0, sat, false, C);
            testCase.verifyEqual(norm(sat.xMat(1, 4:6)), sqrt(C.MU_E / 7000), "RelTol", 1e-12);
        end
    end

    methods (Test)
        function testSunDeclinationAtDecemberSolstice(testCase)
            % Fails if the Sun declination a quarter year after the September equinox is not -23.4 deg.
            % Regression test: [-1 0 0] is the September equinox; a
            % quarter year later the Sun declination must be -23.4 deg.
            d = propagateDirSun([0, 0.25 * 2*pi / testCase.C.OM_S], [-1; 0; 0]);
            testCase.verifyEqual(asind(d(2, 3)), -23.4, "AbsTol", 1e-6);
        end
    end
end
