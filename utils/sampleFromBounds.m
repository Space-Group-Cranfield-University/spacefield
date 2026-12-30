function sample = sampleFromBounds(bounds, isInteger)
% SAMPLEFROMBOUNDS Uniform sample between bounds, or a fixed value.
%
%   sample = sampleFromBounds(bounds) returns bounds if scalar, otherwise a
%   uniform real sample in [bounds(1), bounds(2)].
%   sample = sampleFromBounds(bounds, true) returns a uniform integer in
%   bounds(1)..bounds(2).
%
%   See also sampleRandomConstellationParameters.
    if nargin < 2
        isInteger = 0;
    end
    if isscalar(bounds)
        sample = bounds;
    elseif isInteger
        sample = bounds(1) - 1 + randi(bounds(2) - bounds(1) + 1);
    else
        sample = bounds(1) + rand*(bounds(2) - bounds(1));
    end
end