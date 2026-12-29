# spacefield tests

Unit tests for the spacefield library, written with `matlab.unittest`.

## Running

From the spacefield root folder in MATLAB:

| Command | What it runs |
|---|---|
| `buildtool test` | All tests except known bugs; fails on any failure (R2022b or later) |
| `buildtool knownbugs` | Only tests tagged `KnownBug` (expected to fail until fixed) |
| `runSpacefieldTests` | Same as `buildtool test`, any release |
| `runSpacefieldTests(true)` | Same as `buildtool knownbugs`, any release |
| `setupSpacefield; runtests("tests/astronomy/KeplerianConversionsTest.m")` | One test class |

GitHub Actions runs `buildtool test` on every push and pull request (`.github/workflows/tests.yml`).

## Layout

- One folder per library folder (`tests/astronomy/` tests `astronomy/`).
- One test class per group of related functions.
- Each class header says what it tests and how to run it.
- Each test method says what it checks and "Fails if ...".

## Known bugs

A test that reproduces an unfixed bug is tagged `KnownBug` and names the bug ID. When the bug is fixed, the tag is removed in the same commit, so the test becomes a regression test.

| Test | Bug |
|---|---|
| `KeplerianConversionsTest/testCartToKepErrorsOnZeroRadius` | `convertCartToKep` returns zeros instead of an error on zero radius |
| `KeplerianConversionsTest/testCartToKepWrapsAopForEquatorialOrbit` | `convertCartToKep` does not wrap the argument of perigee for equatorial orbits |
| `KeplerianConversionsTest/testKeplerEquationResidualIsSmall` | `convert_anomaly_M2E` (fsolve) leaves residuals up to about 1e-6 rad |
| `KeplerianConversionsTest/testTrueMeanTrueRoundTrip` | true → mean → true anomaly errors up to about 3e-4 rad at e = 0.9 |
