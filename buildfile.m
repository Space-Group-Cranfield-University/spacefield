function plan = buildfile
% Build plan for spacefield (needs MATLAB R2022b or later).
%
%   buildtool            % same as "buildtool test"
%   buildtool test       % run all tests except known bugs; fails on any failure
%   buildtool knownbugs  % run only tests reproducing unfixed bugs (report only)

    plan = buildplan(localfunctions);
    plan.DefaultTasks = "test";
end

function testTask(~)
% Run the test suite (known-bug tests excluded) and fail on any failure.
    results = runSpacefieldTests(false);
    assertSuccess(results);
end

function knownbugsTask(~)
% Run tests that reproduce known, unfixed bugs. Does not fail the build.
    runSpacefieldTests(true);
end
