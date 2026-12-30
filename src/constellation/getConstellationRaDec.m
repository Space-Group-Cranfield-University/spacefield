function OBS = getConstellationRaDec(OBS)
% GETCONSTELLATIONRADEC Adds the RA-Dec history (.raDecMat) to each satellite.
%
%   OBS = getConstellationRaDec(OBS)
%
%   Inputs:
%     OBS - propagated satellites with .xMat (N,6)
%
%   Outputs:
%     OBS - with .raDecMat (N,3) = [r km, ra rad in [0, 2 pi), dec rad]
%
%   See also convertPositionToRaDec, plotGroundTracks.
    for j = 1:size(OBS, 2)
        OBS(j).raDecMat = zeros(size(OBS(j).xMat, 1), 3);
        for k = 1:size(OBS(j).xMat, 1)          
            r = OBS(j).xMat(k, :);
            raDec = convertPositionToRaDec(r, 1);
            OBS(j).raDecMat(k, :) = raDec';
        end
    end
end