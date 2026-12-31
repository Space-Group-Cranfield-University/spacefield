function rTrgAugmentedMat = sampleTargetPopulationFromDistribution(nTrg, fileNames, dataFolder, R_E)
% SAMPLETARGETPOPULATIONFROMDISTRIBUTION Random target positions from altitude,
% declination and size distributions.
%
%   rTrgAugmentedMat = sampleTargetPopulationFromDistribution(nTrg, fileNames)
%   rTrgAugmentedMat = sampleTargetPopulationFromDistribution(nTrg, fileNames, dataFolder, R_E)
%
%   Inputs:
%     nTrg       - (1,1) number of samples
%     fileNames  - (1,3) string: altitude, declination and size
%                  distribution files (see importAltitudeData etc.)
%     dataFolder - default "data"
%     R_E        - Earth radius [km], default 6371
%
%   Outputs:
%     rTrgAugmentedMat - (nTrg,4) [x, y, z ECI km, diameter m]; right
%                        ascension uniform in [0, 2 pi)
%
%   Assumptions:
%     Needs the Statistics and Machine Learning Toolbox (randsample). Uses
%     the global random stream. Used as the Monte Carlo target sample of the
%     geometric coverage.
%
%     The altitude and declination files hold spatial densities [1/km^3]:
%     each bin is weighted by its volume, proportional to r^2 and to
%     cos(declination). Altitude and declination are sampled independently.
%
%   History:
%     2026-12-31: volume weights added (densities were sampled as object
%     counts, which placed too many targets at high declinations).
%
%   See also estimateGeometricCoverage, sampleTargetPopulationFromCelestrak.
    arguments
        nTrg
        fileNames
        dataFolder = 'data'
        R_E = initializeAstronomicalConstants().R_E
    end
    [AltitudeData, DeclinationData, SizeData] = loadMasterDistributions(fileNames, dataFolder);
    % Spatial density times bin volume = number of objects per bin.
    AltitudeData{:,2} = AltitudeData{:,2} .* (R_E + AltitudeData{:,1}).^2;
    AltitudeData{:,2} = AltitudeData{:,2}/sum(AltitudeData{:,2});
    DeclinationData{:,2} = DeclinationData{:,2} .* cosd(DeclinationData{:,1});
    DeclinationData{:,2} = DeclinationData{:,2}/sum(DeclinationData{:,2});
    SizeData{:,2} = SizeData{:,2}/(sum(SizeData{:,2})); 
    sizeSample = randsample(SizeData{:,1}, nTrg, true, SizeData{:,2});
    altitudeSample = randsample(AltitudeData{:,1}, nTrg, true, AltitudeData{:,2});
    declinationSample = deg2rad(randsample(DeclinationData{:,1}, nTrg, true, DeclinationData{:,2}));
    sample = zeros(nTrg, 4);
    for k = 1:nTrg
        raSampleTemp = rand()*2*pi;
        sizeSampleTemp = sizeSample(k);
        altitudeSampleTemp = altitudeSample(k);
        declinationSampleTemp = declinationSample(k);
        radiusTemp = altitudeSampleTemp + R_E;
        x = radiusTemp * cos(raSampleTemp) * cos(declinationSampleTemp);
        y = radiusTemp * sin(raSampleTemp) * cos(declinationSampleTemp);
        z = radiusTemp * sin(declinationSampleTemp);
        sampleTemp = [x, y, z, sizeSampleTemp];
        sample(k, :) = sampleTemp;
    end
    rTrgAugmentedMat = sample; % Store the sampled targets in the output variable
end