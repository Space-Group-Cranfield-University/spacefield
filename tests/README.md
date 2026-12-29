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
| `KeplerianConversionsTest/testCartToKepWrapsAopForEquatorialOrbit` | `convertCartToKep` does not wrap the argument of perigee for equatorial orbits || `ForceModelTest/testIsaDensityIsSmallAt400Km` | N4: `getAtmosphericDensity` "ISA" and "USStandard" use altitude in km in formulas written for metres |
| `PropagatorTest/testSunDeclinationAtDecemberSolstice` | N1: `propagateDirSun` obliquity rotation has the wrong sign (Sun declination mirrored) |
| `PropagatorTest/testConstellationJ2RaanPrecesses` | N2: `propagateConstellation` J2 branch adds one step of RAAN drift instead of the accumulated drift |
| `PropagatorTest/testConstellationUsesGivenConstants` | N5: `propagateConstellation` ignores a `CONST` passed as fourth input (`nargin < 5`) |
