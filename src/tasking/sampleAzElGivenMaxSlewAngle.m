function [deltaAzElMat, newAzElMat] = sampleAzElGivenMaxSlewAngle(prevAzEl, OPTIONS, nSamples)
% SAMPLEAZELGIVENMAXSLEWANGLE Random pointing changes within a slew limit.
%
%   [deltaAzEl, newAzEl] = sampleAzElGivenMaxSlewAngle(prevAzEl, OPTIONS)
%   draws OPTIONS.nSamples changes of azimuth and elevation uniformly in a
%   disc of radius OPTIONS.maxSlewAngle (azimuth step scaled by
%   1/sqrt(cos el)), and replaces elevation steps that leave
%   [OPTIONS.minEl, OPTIONS.maxEl] by -+maxSlewAngle/2.
%   [...] = sampleAzElGivenMaxSlewAngle(prevAzEl, OPTIONS, nSamples) sets
%   the number of samples.
%
%   Inputs:
%     prevAzEl - (2,1) previous [azimuth; elevation] [rad]
%     OPTIONS  - greedy options (maxSlewAngle, minEl, maxEl, nSamples)
%
%   Outputs:
%     deltaAzEl - (2,n) steps [rad]
%     newAzEl   - (2,n) new angles [rad]
%
%   Notes:
%     Away from the bounds the true slew angle is at most maxSlewAngle (the
%     1/sqrt(cos el) scaling is conservative; 1/cos el would fill the disc).
%
%   Known issues:
%     Clipped samples keep their azimuth step: near a bound the slew
%     angle can exceed maxSlewAngle by up to about 12%.
    prevEl = prevAzEl(2);
    a = 1/sqrt(cos(prevEl));
    if nargin < 3
        nSamples = OPTIONS.nSamples;
    end
    radiusSamples = OPTIONS.maxSlewAngle * sqrt(rand([1, nSamples]));
    thetaSamples = 2 * pi * rand([1,nSamples]);
    xSamples = radiusSamples .* cos(thetaSamples);
    deltaElSamples = radiusSamples .* sin(thetaSamples);
    deltaAzSamples = a * xSamples;
    index_high = find(prevEl + deltaElSamples > OPTIONS.maxEl);
    index_low = find(prevEl + deltaElSamples < OPTIONS.minEl);
    deltaElSamples(index_high) = - OPTIONS.maxSlewAngle / 2;
    deltaElSamples(index_low) = OPTIONS.maxSlewAngle / 2;
    deltaAzElMat = [deltaAzSamples; deltaElSamples];
    newAzElMat = prevAzEl + deltaAzElMat;
end