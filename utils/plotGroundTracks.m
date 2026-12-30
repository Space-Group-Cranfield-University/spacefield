function [] = plotGroundTracks(raDecMat, color, lineWidth, Z)
% PLOTGROUNDTRACKS Plot RA-Dec tracks, splitting them at the 0/2 pi wrap.
%
%   plotGroundTracks(raDecMat)
%   plotGroundTracks(raDecMat, color, lineWidth, Z)
%
%   Inputs:
%     raDecMat  - (N,3) [r, ra, dec] (getConstellationRaDec) [rad]
%     color     - line colour, default "red"
%     lineWidth - default 1
%     Z         - height of the lines above a mesh plot, default 100
%
%   See also getConstellationRaDec, plotVisibilityMap.
    if nargin < 4
        Z = 100;
    end
    if nargin < 3
        lineWidth = 1;
    end
    if nargin < 2
        color = "red";
    end
    hold on
    nRaDec = size(raDecMat,1);
    raDecPlot = raDecMat(1,2:3);
    for k = 2:nRaDec
        if abs(raDecMat(k,2) - raDecMat(k-1,2)) > pi
            plot3(rad2deg(raDecPlot(:,1)), rad2deg(raDecPlot(:,2)), Z*ones(size(raDecPlot, 1),1), "Color", color, "LineWidth", lineWidth)
            raDecPlot = raDecMat(k,2:3);
        else
            raDecPlot = [raDecPlot; raDecMat(k,2:3)];
        end
    end
    plot3(rad2deg(raDecPlot(:,1)), rad2deg(raDecPlot(:,2)), Z*ones(size(raDecPlot, 1),1), "Color", color, "LineWidth", lineWidth)
end