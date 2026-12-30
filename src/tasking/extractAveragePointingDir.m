function [meanAz, meanEl, stdAz, stdEl] = extractAveragePointingDir(timeVec, OBS)
% EXTRACTAVERAGEPOINTINGDIR Mean and spread of the pointing angles over observers.
%
%   [meanAz, meanEl, stdAz, stdEl] = extractAveragePointingDir(timeVec, OBS)
%   returns, per time step, the mean and sample standard deviation of the
%   azimuth and elevation in OBS(k).pointingAzElMat over all observers.
%
%   Inputs:
%     timeVec - (1,N) time grid (only its length is used)
%     OBS     - (1,S) observers with .pointingAzElMat (N,2) [rad]
%
%   Outputs:
%     meanAz, meanEl, stdAz, stdEl - (1,N) [rad]
%
%   Known issues:
%     Arithmetic mean of angles: azimuths on both sides of +-pi average
%     to about 0 and inflate the spread. Row 1 of pointingAzElMat is never
%     written by the tasking (zeros).
    meanAz = zeros(1, size(timeVec, 2));
    meanEl = zeros(1, size(timeVec, 2));
    for k = 1:size(OBS, 2)
        for j = 1:size(timeVec, 2)
            meanAz(j) = meanAz(j) + OBS(k).pointingAzElMat(j, 1);
            meanEl(j) = meanEl(j) + OBS(k).pointingAzElMat(j, 2);
        end
    end 
    meanAz = meanAz / size(OBS, 2);
    meanEl = meanEl / size(OBS, 2);
    % Standard deviation
    varAz = zeros(1, size(timeVec, 2));
    varEl = zeros(1, size(timeVec, 2));
    for k = 1:size(OBS, 2)
        for j = 1:size(timeVec, 2)
            varAz(j) = varAz(j) + ...
                ( OBS(k).pointingAzElMat(j, 1) - meanAz(j) )^2;
            varEl(j) = varEl(j) + ...
                ( OBS(k).pointingAzElMat(j, 2) - meanEl(j) )^2;
        end
    end
    varAz = varAz / ( size(OBS, 2) - 1 );
    varEl = varEl / ( size(OBS, 2) - 1 );
    varTh = varAz + varEl;
    stdAz = sqrt( varAz );
    stdEl = sqrt( varEl );
end