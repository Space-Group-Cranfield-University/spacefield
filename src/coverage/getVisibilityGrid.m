function [raMat, decMat, visibilityCountMat] = getVisibilityGrid(rObsMat, dirSun, SensorParameters, D_trg, h_trg, N_radec)
% GETVISIBILITYGRID Number of observers seeing a target on a RA-Dec grid.
%
%   [raMat, decMat, visibilityCountMat] = getVisibilityGrid(rObsMat)
%   [...] = getVisibilityGrid(rObsMat, dirSun, SensorParameters, D_trg, h_trg, N_radec)
%
%   Targets are placed on a sphere of radius 6371 + h_trg km at N_radec
%   declinations in [-pi/2, pi/2] and 2 N_radec right ascensions in
%   [0, 2 pi] (both ends included).
%
%   Inputs:
%     rObsMat          - (S,3) observer ECI positions [km] (default: the
%                        default Walker constellation)
%     dirSun           - (3,1) unit Sun direction, default [1 0 0]' (other
%                        coverage functions default to [-1 0 0]')
%     SensorParameters - struct (getReducedSensorParameters)
%     D_trg            - target size [m], default 0.1
%     h_trg            - target altitude [km], default 800
%     N_radec          - grid size, default 100
%
%   Outputs:
%     raMat, decMat      - (N_radec, 2 N_radec) grid [rad]
%     visibilityCountMat - (N_radec, 2 N_radec) observer counts
%
%   See also countVisibilityFOR, plotVisibilityMap.
    if nargin < 6
        N_radec = 1e2;
    end
    if nargin < 5
        h_trg = 800;
    end
    if nargin < 4
        D_trg = 0.1;
    end
    if nargin < 3
        SensorParameters = getReducedSensorParameters;
    end
    if nargin < 2
        dirSun = [1 0 0]';
    end
    if nargin < 1
        [~, rObsMat] = initializeWalkerConstellation;
    end
    R_e = 6371;
    N = N_radec;
    raVec = linspace(0, 2*pi, 2*N);
    decVec = linspace(-pi/2, pi/2, N);
    [raMat, decMat] = meshgrid(raVec, decVec);
    visibilityCountMat = zeros(N, 2*N);
    for j = 1:(2*N)
        ra = raVec(j);
        for k = 1:N
            dec = decVec(k);
            rTrg = convertRaDecToPosition(R_e+h_trg, ra, dec);
            visibilityCountMat(k, j) = countVisibilityFOR(rTrg, rObsMat, dirSun, D_trg, SensorParameters);
        end
    end
end