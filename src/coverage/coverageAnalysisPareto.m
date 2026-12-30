function RESULTS = coverageAnalysisPareto(nConstellations, nFold, nSatBounds, inBounds, hBounds, excludeSingleOrbits, n_t_season, n_t_day)
% COVERAGEANALYSISPARETO Coverage of random Walker constellations and Pareto front.
%
%   RESULTS = coverageAnalysisPareto(nConstellations) samples
%   nConstellations Walker constellations (sampleRandomConstellationParameters)
%   and computes their seasonal coverage (getSeasonalCoverage, starting
%   from dirSun0 = [-1 0 0]').
%   RESULTS = coverageAnalysisPareto(nConstellations, nFold, nSatBounds,
%   inBounds, hBounds, excludeSingleOrbits, n_t_season, n_t_day)
%
%   Uses parfor. Defaults: nFold 1, nSatBounds [2 100], inBounds
%   [60 90] deg, hBounds 460 km, excludeSingleOrbits 1, n_t_season 4,
%   n_t_day 3 (2 samples per orbit, see getSeasonalCoverage).
%
%   Outputs:
%     RESULTS - struct: nSat, in [deg], h [km], coverage and stdCoverage
%               (numel(nFold), nConstellations), nFold, and with a single
%               nFold the Pareto front nSatPareto, coveragePareto
%
%   Notes:
%     dirSun0 = [-1 0 0] is the September equinox, [1 0 0] the March one.
%     The seasonal mean over equally spaced seasons does not depend on it.
%
%   History:
%     2026-12-30: the progress timer uses timer = tic / toc(timer)
%     (plain toc on parfor workers has no matching tic).
%
%   See also getSeasonalCoverage, estimateParetoFrontier.
    if nargin < 8
        n_t_day = 3;
    end
    if nargin < 7
        n_t_season = 4;
    end
    if nargin < 6
        excludeSingleOrbits = 1;
    end
    if nargin < 5
        hBounds = 460;
    end
    if nargin < 4
        inBounds = [pi/2 - pi/6, pi/2];
    end
    if nargin < 3
        nSatBounds = [2 100];
    end
    if nargin < 2
        nFold = 1;
    end
    dirSun0 = [-1 0 0]';
    nSat = zeros(1, nConstellations);
    in = zeros(1, nConstellations);
    h = zeros(1, nConstellations);
    sizeNFold = max(size(nFold));
    coverage = zeros(sizeNFold, nConstellations);
    stdCoverage = zeros(sizeNFold, nConstellations);
    timer = tic;
    parfor k = 1:nConstellations
        Parameters = sampleRandomConstellationParameters(nSatBounds, inBounds, hBounds, excludeSingleOrbits);
        OBS = initializeWalkerConstellation(Parameters);
        nSat(k) = Parameters.nOrb * Parameters.nSatOrb;
        in(k) = rad2deg(Parameters.in);
        h(k) = Parameters.h;
        for j = 1:sizeNFold
            [coverage(j, k), varCoverage] = getSeasonalCoverage(OBS, dirSun0, n_t_season, n_t_day, nFold(j));
            stdCoverage(j, k) = sqrt(varCoverage);
        end
        currentTime = toc(timer);
        if ~mod(k, 20)
            disp(string(k)+" / "+string(nConstellations)+", time elapsed [s]: "+string(currentTime))
        end
    end
    nSatPareto = [];
    coveragePareto = [];
    if sizeNFold == 1
        [nSatPareto, coveragePareto] = estimateParetoFrontier(nSat, coverage);
    end
    RESULTS.nSat = nSat;
    RESULTS.in = in;
    RESULTS.h = h;
    RESULTS.coverage = coverage;
    RESULTS.stdCoverage = stdCoverage;
    RESULTS.coveragePareto = coveragePareto;
    RESULTS.nSatPareto = nSatPareto;
    RESULTS.nFold = nFold;
end