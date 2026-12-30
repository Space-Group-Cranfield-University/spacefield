function f = plotVisibilityMap(OBS, dirSun, h_trg, D_trg, SensorParameters, rObsMat, N_radec, n_t)
% PLOTVISIBILITYMAP Visibility count on a RA-Dec grid at one instant.
%
%   f = plotVisibilityMap() uses the default Walker constellation.
%   f = plotVisibilityMap(OBS, dirSun, h_trg, D_trg, SensorParameters,
%   rObsMat, N_radec, n_t)
%
%   Optical sensors also get the ground tracks over one orbit (n_t
%   samples).
%
%   Inputs:
%     OBS     - observers
%     dirSun  - (3,1) unit Sun direction, default [-1 0 0]'
%     h_trg   - target altitude [km], default 800
%     D_trg   - target size [m], default 1
%     rObsMat - (S,3) observer positions, default the initial positions
%     N_radec - grid size, default 200
%
%   Outputs:
%     f       - figure handle
%
%   See also getVisibilityGrid, plotMeanVisibilityMap.
    if nargin < 8
        n_t = 50;
    end
    if nargin < 7
        N_radec = 2*1e2;
    end
    if nargin < 1
        OBS = initializeWalkerConstellation;
    end
    if nargin < 6
        rObsMat = getConstellationPositionMatrix(OBS);
    end
    if nargin < 5
        SensorParameters = getReducedSensorParameters;
    end
    if nargin < 4
        D_trg = 1;
    end
    if nargin < 3
        h_trg = 800;
    end
    if nargin < 2
        dirSun = [-1 0 0]';
    end
    [raMat, decMat, visibilityCountMat] = getVisibilityGrid(rObsMat, dirSun, SensorParameters, D_trg, h_trg, N_radec);
    if SensorParameters.sensorType == "optical"
        timeVec = linspace(0, OBS(1).T, n_t);
        OBS = propagateConstellation(timeVec, OBS);
        OBS = getConstellationRaDec(OBS);
        f = figure();
        m = mesh(rad2deg(raMat), rad2deg(decMat), visibilityCountMat);
        hold on
        for k = 1:size(OBS, 2)
            plotGroundTracks(OBS(k).raDecMat)
        end
        m.FaceColor = 'flat';
        view(2)
        axis equal
        xlabel("Right Ascension [deg]", "FontSize", 14);
        ylabel("Declination [deg]", "FontSize", 14);
        %zlabel('Visibility Count');
        title("Visibility Map, h_t = "+string(h_trg)+" km, D_t = "+string(D_trg)+" m", "FontSize", 12);
        colorbar;
        set(gca, "FontSize", 14)
    else
        f = figure();
        m = mesh(rad2deg(raMat), rad2deg(decMat), visibilityCountMat);
        m.FaceColor = 'flat';
        view(2)
        axis equal
        xlabel("Right Ascension [deg]", "FontSize", 14);
        ylabel("Declination [deg]", "FontSize", 14);
        title("Visibility Map, h_t = "+string(h_trg)+" km, D_t = "+string(D_trg)+" m", "FontSize", 12);
        colorbar;
        set(gca, "FontSize", 14)
    end
end