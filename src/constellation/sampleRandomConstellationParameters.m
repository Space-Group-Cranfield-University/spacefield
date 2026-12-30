function Parameters = ...
            sampleRandomConstellationParameters...
            (nSatBounds, inBounds, hBounds, excludeSingleOrbits)
% SAMPLERANDOMCONSTELLATIONPARAMETERS Random Walker constellation parameters.
%
%   Parameters = sampleRandomConstellationParameters(nSatBounds)
%   Parameters = sampleRandomConstellationParameters(nSatBounds, inBounds,
%   hBounds, excludeSingleOrbits)
%
%   The total number of satellites is drawn from nSatBounds, rejecting
%   primes. The number of planes is the product of a random subset of its
%   prime factors (with excludeSingleOrbits = 0, the factor 1 is added so a
%   single plane is possible). F is uniform in 0..nOrb-1.
%
%   Inputs:
%     nSatBounds          - [min max] total satellites
%     inBounds            - inclination bounds [rad], default [60 90] deg
%     hBounds             - altitude [km] bounds or a fixed value, default 460
%     excludeSingleOrbits - default 1
%
%   Outputs:
%     Parameters - struct with h, nOrb, nSatOrb, in, F
%                  (initializeWalkerConstellation input)
%
%   See also sampleFromBounds, coverageAnalysisPareto.
    if nargin < 4
        excludeSingleOrbits = 1;
    end
    if nargin < 3
        hBounds = 460;
    end
    if nargin < 2
        inBounds = [pi/2 - pi/6, pi/2];
    end
    isPrime = 1;
    while isPrime
        nSat = sampleFromBounds(nSatBounds, 1);
        isPrime = isprime(nSat);
    end
    in = sampleFromBounds(inBounds);
    h = sampleFromBounds(hBounds);
    if excludeSingleOrbits
        factorsOfNsat = factor(nSat);
    else
        factorsOfNsat = [ 1, factor(nSat)];
    end
    factorSubsetSize = randi(size(factorsOfNsat, 2));
    nOrbFactors = randsample(factorsOfNsat, factorSubsetSize);
    nOrb = prod(nOrbFactors);
    nSatOrb = nSat / nOrb;
    Parameters.h = h;
    Parameters.nOrb = nOrb;
    Parameters.nSatOrb = nSatOrb;
    Parameters.in = in;
    Parameters.F = randi(nOrb)-1;
end