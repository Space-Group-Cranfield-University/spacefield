# Coverage

Coverage is the fraction of a debris population that a network can see at one instant, whatever its sensors are pointing at. `estimateGeometricCoverage` estimates it by Monte Carlo sampling. A target counts as visible to an optical sensor when it is sunlit, above the Earth's limb, away from the Sun and bright enough. For a radar, it must be above the horizon with enough signal.

With *n*-fold coverage, at least *n* observers must see the target.

## Population data

The population comes from three ESA MASTER distributions: altitude, declination and size. MASTER data cannot be shipped with the library. Export them from [ESA MASTER](https://sdup.esoc.esa.int/) and give their names and folder:

```matlab
files = ["altitude", "declination", "size"];   % without .txt
coverage = estimateGeometricCoverage(rObsMat, dirSun, 1e4, 1, Sensor, 0, ...
    initializeAstronomicalConstants(), files, "data");
```

The files are read from their first line and must have no header. The folder `data_example` shows the format of input files.

The sixth argument is the target size in metres. Zero draws the sizes from the size distribution.

## Accuracy

With *N* sampled targets, the standard error of a coverage *c* is $\sqrt{c(1-c)/N}$: at most 0.5 percentage points for 10,000 targets. Differences between designs that are smaller than this need more samples.

## Averages over time

| Function | Average over |
|---|---|
| `getDailyCoverage` | a time grid, with a fixed Sun direction |
| `getSeasonalCoverage` | one orbit in each of several seasons, with J2 drift of the orbital planes |
| `coverageAnalysisPareto` | many random constellations; returns the best coverage for each number of satellites |
