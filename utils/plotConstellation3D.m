function f = plotConstellation3D(OBS, az, el, rObsMat, orbitFlag, satFlag, n_t)
% PLOTCONSTELLATION3D 3D plot of a constellation over a textured Earth.
%
%   f = plotConstellation3D() default Walker constellation.
%   f = plotConstellation3D(OBS, az, el, rObsMat, orbitFlag, satFlag, n_t)
%
%   Propagates OBS over one orbit (n_t samples, default 50) to draw the
%   orbits (orbitFlag, default 1) and marks the satellites at rObsMat
%   (satFlag, default 1). View angles az = 135 deg, el = 30 deg by default.
%   Uses 2k_earth_daymap_clouds.jpg (not rotated to any epoch).
%
%   Outputs:
%     f - figure handle
%
%   See also propagateConstellation, plotGroundTracks.
    f = figure();
    if nargin < 7
        n_t = 50;
    end
    if nargin < 3
        el = 30;
    end
    if nargin < 2
        az = 135;
    end
    if nargin < 6
        satFlag = 1;
    end
    if nargin < 5
        orbitFlag = 1;
    end
    if nargin < 1
        OBS = initializeWalkerConstellation;
    end
    if nargin < 4
        rObsMat = getConstellationPositionMatrix(OBS);
    end
    timeVec = linspace(0, OBS(1).T, n_t);
    OBS = propagateConstellation(timeVec, OBS);

    axis equal
    %set(gca,'Color','k')
    hold on
    xlabel("X, ECI [km]", "FontSize", 12)
    ylabel("Y, ECI [km]", "FontSize", 12)
    zlabel("Z, ECI [km]", "FontSize", 12)
    
    % Earth surface
    cdata = imread("2k_earth_daymap_clouds.jpg");
    [x,y,z] = sphere(100);
    %z = 0.001*z;
    Re = initializeAstronomicalConstants().R_E;
    earth = surf(Re*x, Re*y, -Re*z);
    set(earth, 'FaceColor', 'texturemap', 'CData', cdata, 'FaceAlpha', 1, 'EdgeColor', 'none'); % "texturemap"
    %surf(X, Y, Z, "EdgeColor", "none", "FaceColor", "b")
    
    % Orbits
    if orbitFlag
        for iOrbits = 1:size(OBS, 2)
            plot3(OBS(iOrbits).xMat(:,1), OBS(iOrbits).xMat(:,2), OBS(iOrbits).xMat(:,3), "Color", "#EDB120", "LineWidth", 1)
        end
    end
    
    % Satellites
    if satFlag
        scatter3(rObsMat(:,1), rObsMat(:,2), rObsMat(:,3), "filled", "v", "MarkerFaceColor", "#D95319")
    end
    
    %lighting phong
    view(az, el)
    axis equal
    set(gca, "FontSize", 12)
    title("Constellation 3D plot", "FontSize", 12)
end