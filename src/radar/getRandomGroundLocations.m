function gndLocationMat = getRandomGroundLocations(N)
% GETRANDOMGROUNDLOCATIONS Random land sites between latitudes -60 and 70 deg.
%
%   gndLocationMat = getRandomGroundLocations(N)
%
%   Samples longitude and latitude uniformly (not uniformly in area) and
%   keeps land points. Needs landmask from MATLAB File Exchange
%   (https://it.mathworks.com/matlabcentral/fileexchange/48661-landmask),
%   which is not shipped with spacefield.
%
%   Outputs:
%     gndLocationMat - (N,2) [longitude, latitude] [rad]
%
%   See also initializeGroundNetwork, searchOptimalRadarNetwork.
    gndLocationMat = zeros(N, 2);
    k = 1;
    while k <= N
        rand_lat = rand*180 - 90;
        rand_lon = rand*360 - 180;
        if rand_lat > -60 && rand_lat < 70 && landmask(rand_lat, rand_lon, 100)
            gndLocationMat(k, :) = deg2rad([rand_lon, rand_lat]);
            k = k+1;
        end
    end
end