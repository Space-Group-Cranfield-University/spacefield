classdef UtilsTest < matlab.unittest.TestCase
    % UTILSTEST Tests for the small conversion and sampling helpers.
    %
    %   Run: setupSpacefield; runtests("tests/utils/UtilsTest.m")

    methods (TestClassSetup)
        function addLibraryToPath(~)
            setupSpacefield();
        end
    end

    methods (Test)
        function testEveryFunctionHasHelp(testCase)
            % Fails if a library function has no help text after its signature.
            root = fileparts(which("setupSpacefield"));
            files = [dir(fullfile(root, "src", "**", "*.m")); dir(fullfile(root, "utils", "*.m"))];
            files = files(~contains({files.folder}, "_depr"));
            testCase.assertGreaterThan(numel(files), 100);
            for k = 1:numel(files)
                lines = readlines(fullfile(files(k).folder, files(k).name));
                lastOfSignature = find(~endsWith(strtrim(lines), "..."), 1);
                testCase.verifyTrue(startsWith(strtrim(lines(lastOfSignature + 1)), "%"), files(k).name + " has no help text");
            end
        end

        function testRodriguesQuarterTurn(testCase)
            % Fails if x rotated by +90 deg about z is not y.
            testCase.verifyEqual(applyRodriguezFormula([1; 0; 0], [0; 0; 1], pi/2), [0; 1; 0], "AbsTol", 1e-15);
        end

        function testRaDecRoundTrip(testCase)
            % Fails if position -> [r; ra; dec] -> position is not the identity
            % or ra is not wrapped to [0, 2 pi) with the flag.
            r = [-3000; -4000; 2000];
            raDec = convertPositionToRaDec(r, true);
            testCase.verifyGreaterThanOrEqual(raDec(2), 0);
            testCase.verifyEqual(convertRaDecToPosition(raDec), r, "AbsTol", 1e-9);
            testCase.verifyEqual(convertRaDecToPosition(raDec(1), raDec(2), raDec(3)), r, "AbsTol", 1e-9);
        end

        function testArcsecConversionsAreInverse(testCase)
            % Fails if the two conversions are not inverse or 1 rad != 206265 arcsec.
            testCase.verifyEqual(convertRadToArcsec(1), 206265);
            testCase.verifyEqual(convertArcsecToRad(convertRadToArcsec(0.123)), 0.123, "RelTol", 1e-15);
        end

        function testLinearRegressionOnExactLine(testCase)
            % Fails if an exact line is not recovered with R^2 = 1.
            x = 1:10;
            [p, rsq] = linearRegression(x, 3*x - 2);
            testCase.verifyEqual(p, [3 -2], "AbsTol", 1e-12);
            testCase.verifyEqual(rsq, 1, "AbsTol", 1e-12);
        end

        function testSampleFromBounds(testCase)
            % Fails if samples leave the bounds, integer samples are not
            % integers, or a scalar is not returned unchanged.
            rng(4);
            s = arrayfun(@(~) sampleFromBounds([3 5], true), 1:200);
            testCase.verifyEqual(unique(s), [3 4 5]);
            r = arrayfun(@(~) sampleFromBounds([0.5 0.7]), 1:200);
            testCase.verifyTrue(all(r >= 0.5 & r <= 0.7));
            testCase.verifyEqual(sampleFromBounds(460), 460);
        end
    end
end
