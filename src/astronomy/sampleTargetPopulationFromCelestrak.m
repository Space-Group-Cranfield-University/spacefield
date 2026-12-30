function TRG = sampleTargetPopulationFromCelestrak(N_t, DATA, sizeFileName, dataFolder, MU, R)
% SAMPLETARGETPOPULATIONFROMCELESTRAK Random targets from a SATCAT-like catalogue.
%
%   TRG = sampleTargetPopulationFromCelestrak(N_t, DATA, sizeFileName)
%   TRG = sampleTargetPopulationFromCelestrak(N_t, DATA, sizeFileName, dataFolder, MU, R)
%
%   Draws N_t catalogue rows with replacement and builds orbits from their
%   apogee, perigee and inclination, with RAAN, AoP and true anomaly uniform
%   in [0, 2 pi); sizes are drawn from the size distribution file.
%
%   Inputs:
%     N_t          - (1,1) number of targets
%     DATA         - table with columns APOGEE, PERIGEE [km altitude] and
%                    INCLINATION [deg]
%     sizeFileName - size distribution file (see importSizeData)
%     dataFolder   - folder of sizeFileName, default "data"
%     MU, R        - gravitational parameter [km^3/s^2] and Earth radius
%                    [km]; defaults from initializeAstronomicalConstants
%
%   Outputs:
%     TRG - (1,N_t) struct array as initializeSingleTarget (plus D_t [m])
%
%   Assumptions:
%     Altitudes are converted with R (default mean radius 6371 km),
%     whereas SATCAT apogee/perigee refer to the equatorial radius. Needs
%     the Statistics and Machine Learning Toolbox (randsample). Uses the
%     global random stream.
%
%   History:
%     2026-12-30: MU and R defaults are set separately (passing MU
%     without R left R undefined). Sizes now include the first size bin
%     (0.106 m), which importSizeData skipped before.
%
%   See also sampleTargetPopulationFromDistribution, importSizeData.
    if nargin < 6
        R = initializeAstronomicalConstants().R_E;
    end
    if nargin < 5
        MU = initializeAstronomicalConstants().MU_E;
    end
    if nargin < 4
        dataFolder = "data";
    end
    if isnumeric(sizeFileName)
        sizeSample = sizeFileName * ones(1, N_t);
    else
        SizeData = importSizeData(sizeFileName, dataFolder);
        SizeData{:,2} = SizeData{:,2}/(sum(SizeData{:,2}));
        sizeSample = randsample(SizeData{:,1}, N_t, true, SizeData{:,2});
    end
    TRG = struct('a', cell(1, N_t), 'e', cell(1, N_t),'in', cell(1, N_t),...
        'raan',cell(1, N_t),'aop', cell(1, N_t),'v', cell(1, N_t),...
        'kep',cell(1, N_t),'x0', cell(1, N_t));
    for k = 1:N_t
        index = randi(size(DATA, 1));
        a   = R + ( DATA.APOGEE(index) + DATA.PERIGEE(index) ) / 2;
        e   = (DATA.APOGEE(index) - DATA.PERIGEE(index)) / ...
            (2 * R + DATA.APOGEE(index) + DATA.PERIGEE(index));
        in  = deg2rad(DATA.INCLINATION(index));
        TRG(k).a = a;
        TRG(k).e = e;
        TRG(k).in = in;
        TRG(k).raan = rand * 2 * pi;
        TRG(k).aop = rand * 2 * pi;
        TRG(k).v = rand * 2 * pi;
        TRG(k).kep  = [TRG(k).a, TRG(k).e, TRG(k).in, TRG(k).raan, ...
                    TRG(k).aop, TRG(k).v]';
        TRG(k).x0 = convertKepToCart(TRG(k).kep, MU);
        TRG(k).D_t = sizeSample(k);
    end
end