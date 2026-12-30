function [ConstellationParameters, bestCoverageValue] = ...
    searchOptimalConstellation(N, OPTIONS)
% SEARCHOPTIMALCONSTELLATION Random search for the Walker constellation with the best coverage.
%
%   [ConstellationParameters, bestCoverageValue] = searchOptimalConstellation(N)
%   [...] = searchOptimalConstellation(N, OPTIONS)
%
%   For nTests independent searches, nRuns random Walker constellations
%   with N - dN to N satellites are drawn (sampleRandomConstellationParameters)
%   and the best coverage kept. Coverage is instantaneous
%   (estimateGeometricCoverage at t = 0) unless OPTIONS.isSeasonal or
%   OPTIONS.isDaily is set. The best of the nTests searches is returned.
%
%   Inputs:
%     N       - maximum number of satellites
%     OPTIONS - struct (getStandardConstellationSearchOptions)
%
%   Outputs:
%     ConstellationParameters - initializeWalkerConstellation input of the
%                               best constellation
%     bestCoverageValue       - its coverage
%
%   Notes:
%     isDaily samples linspace(0, T, n_t_day) including both ends, unlike
%     getSeasonalCoverage.
%
%   History:
%     2026-12-30: OPTIONS.SensorParameters is now given to the
%     constellation, so the seasonal and daily branches use it too (they
%     used getReducedSensorParameters). Ties return the first best search
%     (a tie used to return several).
%
%   See also searchOptimalRadarNetwork, coverageAnalysisPareto.
    arguments
        N
        OPTIONS = getStandardConstellationSearchOptions
    end
    % Parameter extraction
    dN = OPTIONS.dN;
    nRuns = OPTIONS.nRuns;
    nTests = OPTIONS.nTests;
    nFold = OPTIONS.nFold;
    dirSun0 = OPTIONS.dirSun0;
    n_t_season = OPTIONS.n_t_season;
    n_t_day = OPTIONS.n_t_day;
    isSeasonal = OPTIONS.isSeasonal;
    isDaily = OPTIONS.isDaily;
    nTrg = OPTIONS.nTrg;
    SensorParameters = OPTIONS.SensorParameters;
    
    % Search
    bestCoverageMat = zeros(nTests, nRuns);
    meanCoverageVec = zeros(1, nRuns);
    for k = 1:nRuns
        for j = 1:nTests
            Parameters = sampleRandomConstellationParameters([N-dN,N]);
            OBS = initializeWalkerConstellation(Parameters, SensorParameters);
            if isSeasonal
                coverage = getSeasonalCoverage(OBS, dirSun0, n_t_season, n_t_day, nFold);
            elseif isDaily
                timeVecDay = linspace(0, OBS(1).T, n_t_day);
                coverage = getDailyCoverage(timeVecDay, OBS, dirSun0, nFold, nTrg);
            else
                rObsMat = getConstellationPositionMatrix(OBS);
                coverage = estimateGeometricCoverage(rObsMat, dirSun0, nTrg, nFold, SensorParameters);
            end
            if k == 1 || coverage > bestCoverageMat(j, k-1)
                bestCoverageMat(j, k) = coverage;
                bestParameters(j) = Parameters;
            else
                bestCoverageMat(j, k) = bestCoverageMat(j, k-1);
            end
        end
    %disp("Run: "+string(k)+" / "+string(nRuns))
    meanCoverageVec(k) = mean(bestCoverageMat(:, k));
    end
    [~, indexBestCoverage] = max(bestCoverageMat(:, end));
    bestCoverageValue = bestCoverageMat(indexBestCoverage, end);
    ConstellationParameters = bestParameters(indexBestCoverage);
end