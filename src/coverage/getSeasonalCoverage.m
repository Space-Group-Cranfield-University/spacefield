function [meanCoverage, varCoverage, seasonalCoverageVec, timeVecSeason] = getSeasonalCoverage(OBS, dirSun0, n_t_season, n_t_day_season, nFold)
% GETSEASONALCOVERAGE Coverage averaged over seasons and over one orbit.
%
%   [meanCoverage, varCoverage, seasonalCoverageVec, timeVecSeason] = ...
%       getSeasonalCoverage(OBS, dirSun0, n_t_season)
%   [...] = getSeasonalCoverage(OBS, dirSun0, n_t_season, n_t_day_season, nFold)
%
%   For n_t_season equally spaced times over 365 days, the constellation is
%   advanced to that time (J2 RAAN drift and mean anomaly), propagated over
%   one orbital period and its coverage averaged (getDailyCoverage) with the
%   Sun direction of that season (propagateDirSun).
%
%   Inputs:
%     OBS            - observers (initializeWalkerConstellation), with .kep
%                      and .T
%     dirSun0        - (3,1) Sun direction at t = 0
%     n_t_season     - number of seasons sampled
%     n_t_day_season - linspace points over one orbit, default 5; the last
%                      (equal to the first) is dropped, so n_t_day_season - 1
%                      samples are used
%     nFold          - n-fold coverage, default 1
%
%   Outputs:
%     meanCoverage, varCoverage - mean and variance over the seasons
%     seasonalCoverageVec       - (1,n_t_season) mean coverage per season
%     timeVecSeason             - (1,n_t_season) season times [s]
%
%   Known issues:
%     n_t_day_season - 1 samples per orbit (n_t_day = 3 in
%     coverageAnalysisPareto gives 2).
%
%   See also getDailyCoverage, propagateDirSun, coverageAnalysisPareto.
    arguments
        OBS
        dirSun0
        n_t_season
        n_t_day_season = 5
        nFold = 1
    end
    validateObservers(OBS, [], ["kep", "T", "SensorParameters"]);
    yearInSeconds = 365*86400;
    timeVecSeason = linspace(0, yearInSeconds, n_t_season + 1);
    timeVecSeason = timeVecSeason(1:(end-1));
    timeVecDailyWithinSeason = linspace(0, OBS(1).T, n_t_day_season);
    timeVecDailyWithinSeason = timeVecDailyWithinSeason(1:(end-1));
    dirSunMat = propagateDirSun(timeVecSeason, dirSun0);
    seasonalCoverageVec = zeros(1, size(timeVecSeason, 2));
    CONST = initializeAstronomicalConstants();
    for j = 1:size(timeVecSeason, 2)
        % Start the day from the constellation at the j-th season time: RAAN
        % drifted by J2, anomaly advanced (as propagateConstellation(..., true)).
        % Before 2026-12-29 the seasonal state was written to .x0, which
        % propagateConstellation does not read.
        OBS_Day = OBS;
        for k = 1:size(OBS_Day, 2)
            kep0 = OBS(k).kep(:);
            OBS_Day(k).kep = kep0;
            OBS_Day(k).kep(4) = kep0(4) + getRaanRateJ2(kep0, CONST) * timeVecSeason(j);
            OBS_Day(k).kep(6) = kep0(6) + 2*pi * timeVecSeason(j) / OBS(k).T;
        end
        OBS_Day = propagateConstellation(timeVecDailyWithinSeason, OBS_Day);
        dailyCoverageVec = getDailyCoverage(timeVecDailyWithinSeason, OBS_Day, dirSunMat(j, :)', nFold);
        seasonalCoverageVec(j) = mean(dailyCoverageVec);
    end
    meanCoverage = mean(seasonalCoverageVec);
    varCoverage = var(seasonalCoverageVec);
end