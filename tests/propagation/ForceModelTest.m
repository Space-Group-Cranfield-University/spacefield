classdef ForceModelTest < matlab.unittest.TestCase
    % FORCEMODELTEST Tests for accelerations, J2 RAAN rate and density.
    %   J2 is checked against a finite-difference gradient of the J2
    %   potential; the RAAN rate against the sun-synchronous condition.

    properties
        C
        WarningState
    end

    methods (TestClassSetup)
        function addLibraryToPath(testCase)
            setupSpacefield();
            testCase.C = initializeAstronomicalConstants();
        end
    end

    methods (TestMethodSetup)
        function saveWarnings(testCase)
            % getAtmosphericDensity turns off all warnings; restore after each test.
            testCase.WarningState = warning();
            testCase.addTeardown(@() warning(testCase.WarningState));
        end
    end

    methods (Test)
        function testKeplerianAccelerationIsCentralInverseSquare(testCase)
            % Fails if the two-body acceleration is not mu/r^2 towards the centre.
            r = [7000; -1200; 3000];
            a = getKeplerianAcceleration([r; 0; 0; 0], testCase.C);
            testCase.verifyEqual(norm(a), testCase.C.MU_E / norm(r)^2, "RelTol", 1e-14);
            testCase.verifyEqual(a / norm(a), -r / norm(r), "AbsTol", 1e-14);
        end

        function testJ2MatchesGradientOfPotential(testCase)

            % Fails if the J2 acceleration differs from the numerical gradient of the J2 potential.
            C = testCase.C;
            R = C.R_E_NORAD;
            potential = @(r) -C.MU_E * C.J2 * R^2 / (2 * norm(r)^3) * (3 * r(3)^2 / norm(r)^2 - 1);
            r = [5000; 3000; 4000];
            step_km = 1e-3;
            gradient = zeros(3, 1);
            for k = 1:3
                dr = zeros(3, 1); dr(k) = step_km;
                gradient(k) = (potential(r + dr) - potential(r - dr)) / (2 * step_km);
            end
            testCase.verifyEqual(getPerturbationJ2(r, C), gradient, "RelTol", 1e-6);
        end

        function testRaanRateIsSunSynchronousNear98Deg(testCase)

            % Fails if the RAAN rate at 800 km, 98.6 deg differs from 360 deg/year by more than 1 %.
            % 800 km circular orbit: sun-synchronous inclination about 98.6 deg.
            a_km = testCase.C.R_E_NORAD + 800;
            sunSyncRate_radps = 2*pi / (365.2422 * 86400);
            rate = getRaanRateJ2([a_km; 0; deg2rad(98.6); 0; 0; 0], testCase.C);
            testCase.verifyEqual(rate, sunSyncRate_radps, "RelTol", 0.01);
            testCase.verifyEqual(getRaanRateJ2([a_km; 0; pi/2; 0; 0; 0], testCase.C), 0, "AbsTol", 1e-20);
        end

        function testBuildAccelerationModelSumsSelectedTerms(testCase)

            % Fails if the model does not equal two-body plus the selected terms.
            x = [6800; 500; 1200; -0.5; 7.4; 1.0];
            Forces.Model = "J2";
            a = buildAccelerationModel(Forces, testCase.C);
            expected = getKeplerianAcceleration(x, testCase.C) + getPerturbationJ2(x, testCase.C);
            testCase.verifyEqual(a(x), expected, "RelTol", 1e-14);
            twoBody = buildAccelerationModel(struct(), testCase.C);
            testCase.verifyEqual(twoBody(x), getKeplerianAcceleration(x, testCase.C), "RelTol", 1e-14);
        end

        function testExponentialDensityAndDragDirection(testCase)

            % Fails if exponential density or drag magnitude / direction / units are wrong.
            C = testCase.C;
            x = [C.R_E + 400; 0; 0; 0; 7.67; 0];
            rho = getAtmosphericDensity(x, "exponential", C);
            testCase.verifyEqual(rho, C.RHO_0 * exp(-400e3 / C.H_ATM), "RelTol", 1e-14);
            testCase.verifyEqual(getAtmosphericDensity([C.R_E; 0; 0], "exponential", C), C.RHO_0, "RelTol", 1e-14);
            B = 0.02;
            a = getPerturbationDrag(x, B, "exponential", C);
            expected = -0.5 * B * rho * 1e3 * norm(x(4:6)) * x(4:6);
            testCase.verifyEqual(a, expected, "RelTol", 1e-14);
        end
    end

    methods (Test)
        function testTroposphereDensityUsesMetres(testCase)
            % Regression test (altitude in km used in metre formulas).
            % Fails if the sea-level densities are not 1.225 kg/m^3 or the US
            % Standard density at 5 km is not the tabulated 0.7364 kg/m^3.
            C = testCase.C;
            testCase.verifyEqual(getAtmosphericDensity([C.R_E; 0; 0], "ISA", C), 1.225, "RelTol", 1e-3);
            testCase.verifyEqual(getAtmosphericDensity([C.R_E; 0; 0], "USStandard", C), 1.225, "RelTol", 1e-12);
            testCase.verifyEqual(getAtmosphericDensity([C.R_E + 5; 0; 0], "USStandard", C), 0.7364, "RelTol", 1e-3);
        end

        function testTroposphereModelsErrorAt400Km(testCase)
            % Fails if the tropospheric formulas are evaluated at orbital altitude.
            x = [testCase.C.R_E + 400; 0; 0];
            testCase.verifyError(@() getAtmosphericDensity(x, "ISA", testCase.C), ...
                "spacefield:propagation:outsideTroposphere");
            testCase.verifyError(@() getAtmosphericDensity(x, "USStandard", testCase.C), ...
                "spacefield:propagation:outsideTroposphere");
        end

        function testDensityTableMatchesModel(testCase)
            % Fails if the interpolated density differs from NRLMSISE-00 by
            % more than 1e-5 between 200 and 800 km, or above 800 km.
            % Tolerance: about 3 times the error of the 2 km x 1 deg grid.
            testCase.assumeNotEmpty(which("atmosnrlmsise00"), "Aerospace Toolbox not available");
            R = testCase.C.R_E;
            for h_km = [201.3 333.3 517.9 799.1 801]
                for latitude_deg = [-88.7 -31.4 0.3 63.6]
                    x = (R + h_km) * [cosd(latitude_deg); 0; sind(latitude_deg)];
                    testCase.verifyEqual(getAtmosphericDensity(x, "NRLMSIS-00-table"), ...
                        getAtmosphericDensity(x, "NRLMSIS-00"), "RelTol", 1e-5);
                end
            end
        end

        function testDensityLeavesWarningsOn(testCase)
            % Fails if getAtmosphericDensity changes the global warning state.
            before = warning;
            getAtmosphericDensity([testCase.C.R_E + 400; 0; 0], "exponential", testCase.C);
            testCase.verifyEqual(warning, before);
        end
    end
end
