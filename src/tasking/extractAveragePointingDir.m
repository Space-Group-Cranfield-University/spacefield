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
%   Notes:
%     The azimuth mean is circular (angle of the mean unit vector) and its
%     spread uses differences wrapped to (-pi, pi]. Until 2026-12-30 both
%     were arithmetic, which put the mean near 0 and inflated the
%     spread for directions on both sides of +-pi.
    nSteps = size(timeVec, 2);
    nObs = numel(OBS);
    az = zeros(nObs, nSteps);
    el = zeros(nObs, nSteps);
    for k = 1:nObs
        az(k, :) = OBS(k).pointingAzElMat(1:nSteps, 1)';
        el(k, :) = OBS(k).pointingAzElMat(1:nSteps, 2)';
    end
    % Circular mean and spread for the azimuth (wrap at +-pi)
    meanAz = angle(mean(exp(1i * az), 1));
    dAz = angle(exp(1i * (az - meanAz)));
    stdAz = sqrt(sum(dAz.^2, 1) / (nObs - 1));
    meanEl = mean(el, 1);
    stdEl = std(el, 0, 1);
end