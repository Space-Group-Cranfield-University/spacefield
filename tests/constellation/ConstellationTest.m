classdef ConstellationTest < matlab.unittest.TestCase
    % CONSTELLATIONTEST Tests for Walker constellation generation and helpers.
    %
    %   Run: setupSpacefield; runtests("tests/constellation/ConstellationTest.m")

    methods (TestClassSetup)
        function addLibraryToPath(~)
            setupSpacefield();
        end
    end

    methods (Test)
        function testWalkerGeometry(testCase)
            % Fails if the default Walker 20/5/1 constellation at 400 km has
            % the wrong size, radius, plane spacing or inter-plane phasing.
            C = initializeAstronomicalConstants();
            [OBS, rMat] = initializeWalkerConstellation();
            testCase.verifyNumElements(OBS, 20);
            testCase.verifyEqual(vecnorm(rMat, 2, 2), (C.R_E + 400) * ones(20, 1), "RelTol", 2e-4);
            testCase.verifyEqual(diff(unique([OBS.raan])), 2*pi/5 * ones(1, 4), "AbsTol", 1e-12);
            % First satellite of plane 2 leads plane 1 by 2 pi F / T.
            testCase.verifyEqual(OBS(5).v - OBS(1).v, 2*pi * 1 / 20, "AbsTol", 1e-12);
            testCase.verifyEqual(OBS(1).T, computeOrbitalPeriod(C.R_E + 400), "RelTol", 1e-14);
        end

        function testRandomParametersAreValidWalker(testCase)
            % Fails if a sampled constellation has a prime or out-of-range
            % total, a single plane (excluded by default) or F outside 0..nOrb-1.
            rng(3);
            for k = 1:50
                P = sampleRandomConstellationParameters([2 100]);
                nSat = P.nOrb * P.nSatOrb;
                testCase.verifyTrue(nSat >= 2 && nSat <= 100 && ~isprime(nSat));
                testCase.verifyEqual(P.nSatOrb, round(P.nSatOrb));
                testCase.verifyGreaterThan(P.nOrb, 1);
                testCase.verifyTrue(P.F >= 0 && P.F <= P.nOrb - 1);
            end
        end

        function testPositionMatrix(testCase)
            % Fails if positions are not taken from x0 or xMat(timestep, :).
            S(1).x0 = [1 2 3 0 0 0]'; S(1).xMat = [1 2 3 0 0 0; 4 5 6 0 0 0];
            S(2).x0 = [7 8 9 0 0 0]'; S(2).xMat = [7 8 9 0 0 0; 1 1 1 0 0 0];
            testCase.verifyEqual(getConstellationPositionMatrix(S), [1 2 3; 7 8 9]);
            testCase.verifyEqual(getConstellationPositionMatrix(S, 2), [4 5 6; 1 1 1]);
        end

        function testMinimumDistance(testCase)
            % Fails if the nearest-neighbour distance or index is wrong for
            % three satellites on a line at x = 0, 1, 5 km.
            x = [0, 1, 5];
            for k = 1:3
                OBS(k).xMat = [x(k) 0 0 0 0 0]; %#ok<AGROW>
            end
            [d, tag] = computeMinimumDistanceBetweenConstellationSatellites(OBS);
            testCase.verifyEqual(d, [1 1 4]);
            testCase.verifyEqual(tag, [2 1 2]);
        end
    end
end
