classdef ImportTest < matlab.unittest.TestCase
    % IMPORTTEST Tests for the ESA MASTER and SATCAT importers on small synthetic files.
    %   The MASTER files have no header line and 19 space-separated columns
    %   with leading spaces; column 16 is the object density.
    %
    %   Run: setupSpacefield; runtests("tests/import/ImportTest.m")

    properties
        folder
    end

    methods (TestClassSetup)
        function addLibraryToPath(~)
            setupSpacefield();
        end
    end

    methods (TestMethodSetup)
        function writeFiles(testCase)
            fixture = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
            testCase.folder = fixture.Folder;
            fid = fopen(fullfile(testCase.folder, "master.txt"), "w");
            x = [407, 421, 435];
            density = [1e-9, 2e-9, 3e-9];
            for k = 1:3
                fprintf(fid, "  %f%s     %.4E 0.0000E+00      0      %.4E\n", x(k), repmat('         0', 1, 14), density(k), density(k));
            end
            fclose(fid);
        end
    end

    methods (Test)
        function testMasterImportersReadEveryLine(testCase)
            % Regression test (the first line was skipped as a
            % header). Fails if a row is lost or the density column is wrong.
            for importer = {@importAltitudeData, @importSizeData}
                T = importer{1}("master", testCase.folder);
                testCase.verifyEqual(height(T), 3);
                testCase.verifyEqual(T{:, 1}, [407; 421; 435], "AbsTol", 1e-9);
                testCase.verifyEqual(T{:, 2}, [1e-9; 2e-9; 3e-9], "RelTol", 1e-12);
            end
            D = importDeclinationData("master", testCase.folder);
            testCase.verifyEqual(height(D), 3);
            testCase.verifyEqual(D{:, 2}, [1e-9; 2e-9; 3e-9], "RelTol", 1e-12);
        end

        function testSamplesFillVolumeForUniformDensity(testCase)
            % Regression test (densities were sampled as object counts).
            % Fails if a uniform spatial density does not give positions
            % uniform in volume: mean |sin(declination)| = 1/2, and mean
            % radius (3/4)(r2^4 - r1^4)/(r2^3 - r1^3). Tolerance: 5 standard
            % errors for 1e5 samples.
            writeDistribution(testCase.folder, "h", 405:10:1995);
            writeDistribution(testCase.folder, "dec", -87.5:5:87.5);
            writeDistribution(testCase.folder, "size", [0.1 0.2]);
            rng(1);
            n = 1e5;
            X = sampleTargetPopulationFromDistribution(n, ["h", "dec", "size"], testCase.folder, 6371);
            r = vecnorm(X(:, 1:3), 2, 2);
            r1 = 6771; r2 = 8371;
            testCase.verifyEqual(mean(abs(X(:, 3)) ./ r), 0.5, "AbsTol", 5 * 0.289 / sqrt(n) + 1e-3); % 1e-3: 5 deg bins
            testCase.verifyEqual(mean(r), 0.75 * (r2^4 - r1^4) / (r2^3 - r1^3), "AbsTol", 5 * 462 / sqrt(n));
        end

        function testMasterCacheReloadsChangedFile(testCase)
            % Table cache. Fails if the cached tables differ from a direct
            % read, if a rewritten file is not read again, or if a missing
            % file does not raise spacefield:import:fileNotFound.
            clear loadMasterDistributions
            names = ["master", "master", "master"];
            [A, D, S] = loadMasterDistributions(names, testCase.folder);
            testCase.verifyEqual(A, importAltitudeData("master", testCase.folder));
            testCase.verifyEqual(D, importDeclinationData("master", testCase.folder));
            testCase.verifyEqual(S, importSizeData("master", testCase.folder));
            fid = fopen(fullfile(testCase.folder, "master.txt"), "a");
            fprintf(fid, "  %f%s     %.4E 0.0000E+00      0      %.4E\n", 449, repmat('         0', 1, 14), 4e-9, 4e-9);
            fclose(fid);
            A2 = loadMasterDistributions(names, testCase.folder);
            testCase.verifyEqual(height(A2), 4);
            testCase.verifyError(@() loadMasterDistributions(["master", "master", "nofile"], testCase.folder), ...
                "spacefield:import:fileNotFound");
            clear loadMasterDistributions
        end

        function testSatcatImporterIsAFunction(testCase)
            % Regression test (it was a script). Fails if one data
            % row of a SATCAT CSV is not read.
            header = "INTLDES,NORAD_CAT_ID,OBJECT_TYPE,SATNAME,COUNTRY,LAUNCH,SITE,DECAY,PERIOD,INCLINATION,APOGEE,PERIGEE,COMMENT,COMMENTCODE,RCSVALUE,RCS_SIZE,FILE,LAUNCH_YEAR,LAUNCH_NUM,LAUNCH_PIECE,CURRENT,OBJECT_NAME,OBJECT_ID,OBJECT_NUMBER";
            row = "1998-067A,25544,PAYLOAD,ISS (ZARYA),ISS,20/11/1998,TTMTR,,92.9,51.64,420,415,,,0,LARGE,1,1998,67,A,Y,ISS (ZARYA),1998-067A,25544";
            writelines([header; row], fullfile(testCase.folder, "satcat.csv"));
            T = importLEOData(testCase.folder, "satcat.csv");
            testCase.verifyEqual(height(T), 1);
            testCase.verifyEqual(T.NORAD_CAT_ID, 25544);
            testCase.verifyEqual(T.INCLINATION, 51.64, "AbsTol", 1e-12);
        end
    end
end

function writeDistribution(folder, name, x)
% MASTER-like file with the same density in every bin.
    fid = fopen(fullfile(folder, name + ".txt"), "w");
    for k = 1:numel(x)
        fprintf(fid, "  %f%s     %.4E 0.0000E+00      0      %.4E\n", x(k), repmat('         0', 1, 14), 1e-9, 1e-9);
    end
    fclose(fid);
end
