function [minConstellationDistanceMat, taggedSatMat] = ...
    computeMinimumDistanceBetweenConstellationSatellites(OBS)
% COMPUTEMINIMUMDISTANCEBETWEENCONSTELLATIONSATELLITES Nearest-neighbour distance over time.
%
%   [minDistMat, taggedSatMat] = computeMinimumDistanceBetweenConstellationSatellites(OBS)
%
%   Inputs:
%     OBS          - (1,S) propagated observers with .xMat (N,6) [km]
%
%   Outputs:
%     minDistMat   - (N,S) distance from each satellite to its nearest
%                    neighbour [km] (1e5 if S = 1)
%     taggedSatMat - (N,S) index of that neighbour
    minConstellationDistanceMat = 1e5*ones(size(OBS(1).xMat, 1), size(OBS, 2));
    taggedSatMat = 1e5*ones(size(OBS(1).xMat, 1), size(OBS, 2));
    for k = 1:size(OBS, 2)
        rPrimaryMat = OBS(k).xMat(:, 1:3);
        minConstellationDistanceVec = 1e5*ones(size(OBS(k).xMat, 1), 1);
        for j = 1:(size(OBS, 2)-1)
            index = j;
            if j >= k
                index = index + 1;
            end
            rSecondaryMat = OBS(index).xMat(:, 1:3);
            deltaMat = rPrimaryMat - rSecondaryMat;
            for l = 1:size(deltaMat, 1)
                deltaRcurrent = norm(deltaMat(l, :));
                if deltaRcurrent < minConstellationDistanceVec(l)
                    minConstellationDistanceVec(l) = deltaRcurrent;
                    taggedSatMat(l, k) = index;
                end
            end
        end
        minConstellationDistanceMat(:, k) = minConstellationDistanceVec;
    end
end