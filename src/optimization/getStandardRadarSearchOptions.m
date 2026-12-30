function OPTIONS = getStandardRadarSearchOptions()
% GETSTANDARDRADARSEARCHOPTIONS Default options of searchOptimalRadarNetwork.
%
%   OPTIONS = getStandardRadarSearchOptions()
%
%   Fields: nRuns = 100, RadarParameters = getStandardRadar, dirSun =
%   [-1 0 0]', nFold = 1, nTrg = 1e4.
%
%   See also searchOptimalRadarNetwork.
    OPTIONS.nRuns = 100;
    OPTIONS.RadarParameters = getStandardRadar;
    OPTIONS.dirSun = [-1 0 0]';
    OPTIONS.nFold = 1;
    OPTIONS.nTrg = 1e4;
end