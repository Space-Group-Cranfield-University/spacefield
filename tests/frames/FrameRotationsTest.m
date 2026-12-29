classdef FrameRotationsTest < matlab.unittest.TestCase
    % FRAMEROTATIONSTEST Tests for the rotation matrices in frames/.
    %   References are geometric: orthonormality, known axis mappings and
    %   the sidereal period.

    properties (Constant)
        TOL = 1e-12
    end

    methods (TestClassSetup)
        function addLibraryToPath(~)
            setupSpacefield();
        end
    end

    methods (Test)
        function testEcefToEciIsIdentityAtEpochAndAfterSiderealDay(testCase)
            % Fails if ECEF and ECI do not coincide at t = 0 and after one sidereal day.
            C = initializeAstronomicalConstants();
            testCase.verifyEqual(getRotationMatrixECEFToECI(0), eye(3), "AbsTol", testCase.TOL);
            siderealDay_s = 2*pi / C.OM_E;
            testCase.verifyEqual(getRotationMatrixECEFToECI(siderealDay_s), eye(3), "AbsTol", 1e-9);
        end

        function testEcefToEciQuarterDayMapsXToY(testCase)

            % Fails if the rotation is not a positive (eastward) spin about z.
            C = initializeAstronomicalConstants();
            DCM = getRotationMatrixECEFToECI(0.25 * 2*pi / C.OM_E);
            testCase.verifyEqual(DCM * [1; 0; 0], [0; 1; 0], "AbsTol", 1e-12);
            testCase.verifyEqual(DCM * [0; 0; 1], [0; 0; 1], "AbsTol", testCase.TOL);
        end

        function testLvlhToEciIsProperRotationAlignedWithOrbit(testCase)

            % Fails if LVLH axes are not orthonormal, right-handed, radial / prograde / orbit-normal.
            x = [6524.834; 6862.875; 6448.296; 4.901327; 5.533756; -1.976341];
            DCM = getRotationMatrixLVLHToECI(x);
            testCase.verifyEqual(DCM' * DCM, eye(3), "AbsTol", testCase.TOL);
            testCase.verifyEqual(det(DCM), 1, "AbsTol", testCase.TOL);
            testCase.verifyEqual(DCM(:, 1), x(1:3) / norm(x(1:3)), "AbsTol", testCase.TOL);
            h = cross(x(1:3), x(4:6));
            testCase.verifyEqual(DCM(:, 3), h / norm(h), "AbsTol", testCase.TOL);
            testCase.verifyGreaterThan(dot(DCM(:, 2), x(4:6)), 0, "e_y must be prograde");
        end

        function testLvlhIsIdentityForEquatorialPrograde(testCase)

            % Fails if LVLH differs from ECI for r along x, v along y.
            DCM = getRotationMatrixLVLHToECI([7000; 0; 0; 0; 7.5; 0]);
            testCase.verifyEqual(DCM, eye(3), "AbsTol", testCase.TOL);
        end

        function testLocalBoresightPointsToNadir(testCase)

            % Fails if the local z axis (boresight) does not point to nadir.
            DCM = getRotationMatrixLocalToLVLH();
            testCase.verifyEqual(det(DCM), 1, "AbsTol", testCase.TOL);
            testCase.verifyEqual(DCM * [0; 0; 1], [-1; 0; 0], "AbsTol", testCase.TOL);
            x = [0; 7000; 0; -7.5; 0; 0];
            boresight_ECI = getRotationMatrixLocalToECI(x) * [0; 0; 1];
            testCase.verifyEqual(boresight_ECI, -x(1:3) / norm(x(1:3)), "AbsTol", testCase.TOL);
        end
    end
end
