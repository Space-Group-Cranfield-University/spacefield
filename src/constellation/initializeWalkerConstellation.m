function [Constellation, rMat] = initializeWalkerConstellation(Parameters, SensorParameters, dirPointing, Constants)
% INITIALIZEWALKERCONSTELLATION Walker delta constellation with sensors.
%
%   [Constellation, rMat] = initializeWalkerConstellation() 5 planes x 4
%   satellites, 400 km, 75 deg, F = 1.
%   [Constellation, rMat] = initializeWalkerConstellation(Parameters,
%   SensorParameters, dirPointing, Constants)
%
%   Plane j has RAAN raan + 2 pi (j-1)/nOrb; satellite k of plane j has
%   argument of latitude 2 pi (k-1)/nSatOrb + 2 pi F (j-1)/(nOrb nSatOrb).
%   Near-circular orbits (e = 1e-4, AoP = 1e-3 rad) avoid the singular
%   cases of the Keplerian conversions.
%
%   Inputs:
%     Parameters       - struct with nOrb, nSatOrb, h [km], in [rad], F
%                        (Walker phasing, 0..nOrb-1), optional raan [rad]
%     SensorParameters - copied to every satellite
%                        (getReducedSensorParameters)
%     dirPointing      - initial pointing passed to
%                        setInitialPointingDirections, default 0
%     Constants        - constants (R_E, MU_E)
%
%   Outputs:
%     Constellation - (1, nOrb nSatOrb) structs with a, T, e, in, raan, aop,
%                     v, kep, x0 (ECI [km, km/s]), SensorParameters and
%                     pointing fields
%     rMat          - (S,3) initial positions [km]
%
%   See also sampleRandomConstellationParameters, propagateConstellation,
%   setConstellationSensors.
    if nargin < 1
        Parameters.h = 400;
        Parameters.nOrb = 5;
        Parameters.nSatOrb = 4;
        Parameters.in = deg2rad(75);
        Parameters.F = 1;
    end
    if nargin < 2
        SensorParameters = getReducedSensorParameters;
    end
    if nargin < 3
        dirPointing = 0;
    end
    if nargin < 4
        Constants = initializeAstronomicalConstants();
    end

    if ~isfield(Parameters, 'raan')
        Parameters.raan = 0;
    end

    % Extract parameters
    nOrb = Parameters.nOrb;
    nSatOrb = Parameters.nSatOrb;
    h = Parameters.h;
    in = Parameters.in;
    firstRaan = Parameters.raan;
    F = Parameters.F;
    a = Constants.R_E + h;
    
    % Initialise structure
    N_t = nSatOrb*nOrb;
    Constellation = struct('a', cell(1, N_t), 'e', cell(1, N_t),'in', cell(1, N_t),...
        'raan',cell(1, N_t),'aop', cell(1, N_t),'v', cell(1, N_t),...
        'kep',cell(1, N_t),'x0', cell(1, N_t));

    % Initialise Constellation
    for j = 1:nOrb
        raan = firstRaan + 2*pi/nOrb*(j-1);
        N = (j-1)*nSatOrb;
        for k = 1:nSatOrb
            Constellation(k+N).a = Constants.R_E + h;
            Constellation(k+N).T = computeOrbitalPeriod(a);
            Constellation(k+N).e = 1e-4;
            Constellation(k+N).in = in;
            Constellation(k+N).raan = raan;
            Constellation(k+N).aop = 1e-3;
            Constellation(k+N).v = (k - 1) * 2*pi/nSatOrb + (j-1) * F * 2 * pi / N_t;
            Constellation(k+N).kep  = [Constellation(k+N).a Constellation(k+N).e ...
                                    Constellation(k+N).in Constellation(k+N).raan ...
                                    Constellation(k+N).aop Constellation(k+N).v]';
            Constellation(k+N).x0 = convertKepToCart(Constellation(k+N).kep, Constants.MU_E);
        end
    end
    rMat = getConstellationPositionMatrix(Constellation);
    Constellation = setConstellationSensors(Constellation, SensorParameters);
    Constellation = setInitialPointingDirections(dirPointing, Constellation);
end