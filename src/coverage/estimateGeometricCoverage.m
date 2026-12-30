function coverage = estimateGeometricCoverage(rObsMat, dirSun, nTrg, nFold, SensorParameters, D_trg, CONST, fileNames, dataFolder)
% ESTIMATEGEOMETRICCOVERAGE Fraction of the debris population visible at one instant.
%
%   coverage = estimateGeometricCoverage(rObsMat) samples 1e4 targets from
%   the ESA MASTER 2024 LEO distributions and returns the fraction visible
%   to at least one observer (Monte Carlo).
%   coverage = estimateGeometricCoverage(rObsMat, dirSun, nTrg, nFold,
%   SensorParameters, D_trg, CONST, fileNames, dataFolder)
%
%   Inputs:
%     rObsMat          - (S,3) observer ECI positions [km]
%     dirSun           - (3,1) unit Sun direction, default [-1 0 0]'
%     nTrg             - number of sampled targets, default 1e4
%     nFold            - observers needed (n-fold coverage), default 1
%     SensorParameters - struct (getReducedSensorParameters)
%     D_trg            - target size [m]; 0 (default) samples sizes from
%                        the population
%     CONST            - constants (R_E)
%     fileNames, dataFolder - population files (default
%                        data/esa-master-2024-leo-*)
%
%   Outputs:
%     coverage         - fraction of targets visible, in [0, 1]
%
%   History:
%     2026-12-30: MASTER tables read once (loadMasterDistributions)
%     and visibility computed for all targets at once
%     (computeVisibilityMatrixFOR); same random draws and same result as
%     the per-target loop (checked in CoverageTest).
%
%   See also sampleTargetPopulationFromDistribution,
%   isTargetVisibleToConstellation_FOR, integrateMonteCarlo.
    if nargin < 9
        dataFolder = 'data';
    end
    if nargin < 8
        fileNames = "esa-master-2024-leo-"+["altitude", "declination", "size-above-10-cm"];
    end
    if nargin < 7
        CONST = initializeAstronomicalConstants();
    end
    if nargin < 6
        D_trg = 0;
    end
    if nargin < 5
        SensorParameters = getReducedSensorParameters;
    end
    if nargin < 4
        nFold = 1;
    end
    if nargin < 3
        nTrg = 1e4;
    end
    if nargin < 2
        dirSun = [-1, 0, 0]';
    end
    rTrgAugmentedMat = sampleTargetPopulationFromDistribution(nTrg, fileNames, dataFolder, CONST.R_E);
    if ~D_trg
        sizes = rTrgAugmentedMat(:, 4);
    else
        sizes = D_trg;
    end
    visibilityMat = computeVisibilityMatrixFOR(rTrgAugmentedMat(:, 1:3), rObsMat, dirSun, sizes, SensorParameters);
    coverage = mean(sum(visibilityMat, 2) >= nFold);
end