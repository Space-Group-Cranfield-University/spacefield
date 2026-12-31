# Getting started

## Requirements

MATLAB with these toolboxes:

| Toolbox | Needed for |
|---|---|
| Statistics and Machine Learning | sampling target populations, random constellations and measurement noise |
| Aerospace | atmospheric density, used by the default target propagation |
| Parallel Computing | optional: speeds up target propagation and `coverageAnalysisPareto` |

The library is tested on R2025b.

## Installation

Download the repository, open its folder in MATLAB and run once per session:

```matlab
setupSpacefield
```

This adds the library folders to the path. To check the installation, run `buildtool test`.

## First simulation

The script `examples/quickStart.m` simulates one hour of a 20-satellite optical constellation that tracks 50 objects. It needs no data files.

```{literalinclude} ../examples/quickStart.m
:language: matlab
:start-at: rng(1)
```

`HISTORY` holds what happened at every time step and `METRICS` what follows from it. See [](data_model.md) for their contents.

## Next steps

- Use ground radars: `initializeGroundNetwork` with `getStandardRadar`, then `propagateGroundNetwork`.
- Change how sensors are pointed: `OPTIONS.taskingStrategy` is `"static"`, `"random-greedy"` or `"single-target"`; the settings of the greedy search are in `getStandardGreedyOptions`.
- Estimate how much of a debris population a network can see: [](coverage.md).
