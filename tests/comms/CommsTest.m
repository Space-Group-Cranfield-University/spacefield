classdef CommsTest < matlab.unittest.TestCase
    % COMMSTEST Tests for the data-age model with ground and relay links.
    %   Satellite 1 sits at 7000 km above a station on the equator at t = 0;
    %   satellite 2 is 45 deg towards the pole, below the station horizon
    %   but in line of sight of satellite 1. Positions are held fixed over
    %   20 s (the station moves by about 0.08 deg).
    %
    %   Run: setupSpacefield; runtests("tests/comms/CommsTest.m")

    methods (TestClassSetup)
        function addLibraryToPath(~)
            setupSpacefield();
        end
    end

    methods
        function [timeVec, OBS, station] = scene(~)
            timeVec = [0, 10, 20];
            station = [0, 0];
            u = getRotationMatrixECEFToECI(0) * [1; 0; 0];
            r1 = 7000 * u;
            r2 = 5000 * u + [0; 0; 5000];
            OBS(1).xMat = repmat([r1', 0, 0, 0], 3, 1);
            OBS(2).xMat = repmat([r2', 0, 0, 0], 3, 1);
        end
    end

    methods (Test)
        function testGroundContactAndAgeing(testCase)
            % Fails if the satellite above the station does not stay at age 0
            % or the hidden one does not age by deltaT per step.
            [timeVec, OBS, station] = testCase.scene();
            OPTIONS = struct("minEl", 0, "satToSatCommsEnabled", false, "maxDistance", 1e4);
            age = getTimeSinceLastGroundPacket(timeVec, OBS, station, OPTIONS);
            testCase.verifyEqual(age, [0 0; 0 10; 0 20]);
        end

        function testRelayResetsAge(testCase)
            % Fails if a relay through a satellite in ground contact does not
            % reset the age, or works beyond maxDistance.
            [timeVec, OBS, station] = testCase.scene();
            OPTIONS = struct("minEl", 0, "satToSatCommsEnabled", true, "maxDistance", 1e4);
            testCase.verifyEqual(getTimeSinceLastGroundPacket(timeVec, OBS, station, OPTIONS), zeros(3, 2));
            OPTIONS.maxDistance = 1000;
            testCase.verifyEqual(getTimeSinceLastGroundPacket(timeVec, OBS, station, OPTIONS), [0 0; 0 10; 0 20]);
        end
    end
end
