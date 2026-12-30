function OPTIONS = getStandardConstellationSearchOptions()
% GETSTANDARDCONSTELLATIONSEARCHOPTIONS Default options of searchOptimalConstellation.
%
%   OPTIONS = getStandardConstellationSearchOptions()
%
%   Fields: dN = 0 (satellite range [N - dN, N]), nRuns = 100, nTests = 1,
%   nFold = 1, dirSun0 = [-1 0 0]', n_t_season = 4, n_t_day = 3,
%   isSeasonal = 0, isDaily = 0 (instantaneous coverage), nTrg = 1e4,
%   SensorParameters = getReducedSensorParameters.
%
%   See also searchOptimalConstellation.
    OPTIONS.dN = 0;
    OPTIONS.nRuns = 100;
    OPTIONS.nTests = 1;
    OPTIONS.nFold = 1;
    OPTIONS.dirSun0 = [-1 0 0]';
    OPTIONS.n_t_season = 4;
    OPTIONS.n_t_day = 3;
    OPTIONS.isSeasonal = 0;
    OPTIONS.isDaily = 0;
    OPTIONS.nTrg = 1e4;
    OPTIONS.SensorParameters = getReducedSensorParameters;
end