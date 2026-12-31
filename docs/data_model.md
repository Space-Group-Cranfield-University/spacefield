# Data model

## Units and frames

Orbital quantities are in km, km/s, seconds and radians. Sensor models use SI units, so distances passed to the optics and radar functions are in metres. Positions are Earth-centred inertial (ECI). Trajectories have one row per time step.

Keplerian elements are ordered `[a, e, i, RAAN, argument of perigee, true anomaly]`.

## Observers and targets

A network is a struct array `OBS` with one element per satellite or ground station. The population is a struct array `TRG` with one element per object. Each preparation step adds fields:

| Step | Adds |
|---|---|
| `initializeWalkerConstellation`, `initializeGroundNetwork` | initial state, `SensorParameters` |
| `propagateConstellation`, `propagateGroundNetwork` | `xMat` |
| `setInitialPointingDirections` | `pointingMat`, `pointingAzElMat`, `pointingFrame` |
| `initializeSingleTarget`, `sampleTargetPopulationFromCelestrak` | `kep`, `a`, `x0`, `D_t` |
| `propagateTargetPopulation` | `xMat` |
| `initializeAllTargetStateEstimates` | `xMatEst`, `P` |

All fields, with sizes and units, are listed under `validateObservers` and `validateTargets` in the [validation reference](api/validation.rst). The simulation checks them before it starts and names the field that is missing or has the wrong size.

## Simulation output

`simulateNetwork` does not modify `OBS` and `TRG`. Everything that changes with time is in `HISTORY`:

| Field | Content |
|---|---|
| `targetVisibilityMat` | number of observers that see each target at each step |
| `sensorActivationMat` | number of targets each observer sees at each step |
| `ObservationList` | the (observer, target) pairs of each step |
| `Pointing` | pointing history of each observer |
| `Targets` | state estimates, covariances and position errors, when the filter runs |

`computeSimulationMetrics(HISTORY)` uses nothing else, so you can save `HISTORY` and compute metrics later, for example with a different minimum track length.

`fullDynamicSimulation` does both steps in one call and returns the results in `RESULTS`, `TRG` and `OBS`.
