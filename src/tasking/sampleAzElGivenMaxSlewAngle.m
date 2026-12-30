function [deltaAzElMat, newAzElMat] = sampleAzElGivenMaxSlewAngle(prevAzEl, OPTIONS, nSamples)
% SAMPLEAZELGIVENMAXSLEWANGLE Random pointing changes within a slew limit.
%
%   [deltaAzEl, newAzEl] = sampleAzElGivenMaxSlewAngle(prevAzEl, OPTIONS)
%   draws OPTIONS.nSamples changes of azimuth and elevation uniformly in a
%   disc of radius OPTIONS.maxSlewAngle (azimuth step scaled by
%   1/sqrt(cos el)), and reflects elevation steps that would leave
%   [OPTIONS.minEl, OPTIONS.maxEl].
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
%   History:
%     Until 2026-12-30 out-of-bound elevation steps were replaced by
%     -+maxSlewAngle/2 with the azimuth step kept, which could exceed the
%     slew limit by up to about 12% near a bound.
    arguments
        prevAzEl
        OPTIONS
        nSamples = OPTIONS.nSamples
    end
    prevEl = prevAzEl(2);
    a = 1/sqrt(cos(prevEl));
    radiusSamples = OPTIONS.maxSlewAngle * sqrt(rand([1, nSamples]));
    thetaSamples = 2 * pi * rand([1,nSamples]);
    xSamples = radiusSamples .* cos(thetaSamples);
    deltaElSamples = radiusSamples .* sin(thetaSamples);
    deltaAzSamples = a * xSamples;
    % Reflect elevation steps that leave the bounds: same slew angle,
    % pointing back inside.
    outside = prevEl + deltaElSamples > OPTIONS.maxEl | ...
        prevEl + deltaElSamples < OPTIONS.minEl;
    deltaElSamples(outside) = -deltaElSamples(outside);
    deltaElSamples = min(max(prevEl + deltaElSamples, OPTIONS.minEl), OPTIONS.maxEl) - prevEl;
    deltaAzElMat = [deltaAzSamples; deltaElSamples];
    newAzElMat = prevAzEl + deltaAzElMat;
end