function [meanCoverage, varCoverage, dailyCoverageVec] = getDailyCoverage(timeVecDay, OBS, dirSun, nFold, nSamples, verbose)
% GETDAILYCOVERAGE Coverage over a time grid (one orbit or one day).
%
%   [meanCoverage, varCoverage, dailyCoverageVec] = getDailyCoverage(timeVecDay, OBS)
%   [...] = getDailyCoverage(timeVecDay, OBS, dirSun, nFold, nSamples, verbose)
%
%   Propagates OBS if it has no .xMat (propagateConstellation for optical
%   sensors, propagateGroundNetwork for radar) and computes
%   estimateGeometricCoverage at every step with a fixed Sun direction. An
%   empty struct array (no observers left) has zero coverage.
%
%   Inputs:
%     timeVecDay - (1,N) times [s]
%     OBS        - observers with .SensorParameters (and .xMat (N,6))
%     dirSun     - (3,1) unit Sun direction, default [-1 0 0]'
%     nFold      - n-fold coverage, default 1
%     nSamples   - Monte Carlo targets per step, default 1e4
%     verbose    - print progress every 100 steps, default false
%
%   Outputs:
%     meanCoverage, varCoverage - mean and variance over the steps
%     dailyCoverageVec          - (1,N) coverage per step
%
%   See also estimateGeometricCoverage, getSeasonalCoverage.
    arguments
        timeVecDay
        OBS
        dirSun = [-1, 0, 0]'
        nFold = 1
        nSamples = 1e4
        verbose = false
    end
    if isstruct(OBS) && isempty(OBS)
        meanCoverage = 0;
        varCoverage = 0;
        dailyCoverageVec = zeros(1, size(timeVecDay, 2));
        return
    end
    validateObservers(OBS, [], "SensorParameters");
    if ~isfield(OBS, "xMat") && OBS(1).SensorParameters.sensorType == "optical"
        OBS = propagateConstellation(timeVecDay, OBS);
    elseif ~isfield(OBS, "xMat") && OBS(1).SensorParameters.sensorType == "radar"
        OBS = propagateGroundNetwork(timeVecDay, OBS);
    end
    validateObservers(OBS, size(timeVecDay, 2), "xMat");
    dailyCoverageVec = zeros(1, size(timeVecDay, 2));
    for k = 1:size(timeVecDay, 2)
        rObsMat = getConstellationPositionMatrix(OBS, k);
        dailyCoverageVec(k) = estimateGeometricCoverage(rObsMat, dirSun, nSamples, nFold, OBS(1).SensorParameters);
        if verbose && ~mod(k, 100)
            disp(string(k)+" / "+string(size(timeVecDay, 2)));
        end
    end
    meanCoverage = mean(dailyCoverageVec);
    varCoverage = var(dailyCoverageVec);
end