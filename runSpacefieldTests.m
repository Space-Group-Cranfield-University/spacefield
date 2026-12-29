function results = runSpacefieldTests(includeKnownBugs)
% RUNSPACEFIELDTESTS Run the spacefield unit tests.
%
%   results = runSpacefieldTests()
%   results = runSpacefieldTests(includeKnownBugs)
%
%   Inputs:
%     includeKnownBugs - true to run only the tests tagged "KnownBug",
%                        which reproduce bugs not fixed yet and are
%                        expected to fail [logical] (default false: run
%                        every other test)
%
%   Outputs:
%     results - matlab.unittest.TestResult array
%
%   Runs every test class under tests/ (subfolders included). Works on any
%   MATLAB release with matlab.unittest; buildfile.m calls it for
%   "buildtool test".
%
%   See also setupSpacefield.

    arguments
        includeKnownBugs (1,1) logical = false
    end

    setupSpacefield();
    rootFolder = fileparts(mfilename("fullpath"));
    testFolder = fullfile(rootFolder, "tests");

    suite = matlab.unittest.TestSuite.fromFolder(testFolder, ...
        "IncludingSubfolders", true);
    isKnownBug = matlab.unittest.selectors.HasTag("KnownBug");
    if includeKnownBugs
        suite = suite.selectIf(isKnownBug);
    else
        suite = suite.selectIf(~isKnownBug);
    end

    results = run(suite);
    disp(table(results));
end
