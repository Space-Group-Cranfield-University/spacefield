function [meanCoverage, varCoverage, seasonalCoverageVec, timeVecSeason] = getSeasonalCoverage(OBS, dirSun0, n_t_season, n_t_day_season, nFold)
    yearInSeconds = 365*86400;
    timeVecSeason = linspace(0, yearInSeconds, n_t_season + 1);
    timeVecSeason = timeVecSeason(1:(end-1));
    if nargin < 5
        nFold = 1;
    end
    if nargin < 4
        n_t_day_season = 5;
    end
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