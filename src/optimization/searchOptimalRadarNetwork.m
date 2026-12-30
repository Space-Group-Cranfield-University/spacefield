function bestGndLocationMat = searchOptimalRadarNetwork(N, OPTIONS)
% SEARCHOPTIMALRADARNETWORK Random search for the ground radar network with the best coverage.
%
%   bestGndLocationMat = searchOptimalRadarNetwork(N)
%   bestGndLocationMat = searchOptimalRadarNetwork(N, OPTIONS)
%
%   Draws OPTIONS.nRuns networks of N random land sites
%   (getRandomGroundLocations, needs landmask) and keeps the one with the
%   highest instantaneous coverage.
%
%   Outputs:
%     bestGndLocationMat - (N,2) [longitude, latitude] [rad] (0 if no
%                          network gives positive coverage)
%
%   See also getStandardRadarSearchOptions, initializeGroundNetwork.
    arguments
        N
        OPTIONS = getStandardRadarSearchOptions
    end
    nRuns = OPTIONS.nRuns;
    RadarParameters = OPTIONS.RadarParameters;
    dirSun = OPTIONS.dirSun;
    nFold = OPTIONS.nFold;
    nTrg = OPTIONS.nTrg;
    
    bestCoverage = 0;
    bestGndLocationMat = 0;
    for k = 1:nRuns
        gndLocationMat = getRandomGroundLocations(N);
        [~, rObsMat] = initializeGroundNetwork(gndLocationMat, RadarParameters);
        coverage = estimateGeometricCoverage(rObsMat, dirSun, nTrg, nFold, RadarParameters);
        if coverage > bestCoverage
            bestCoverage = coverage;
            bestGndLocationMat = gndLocationMat;
        end
    end
end