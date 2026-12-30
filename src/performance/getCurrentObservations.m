function currentObservations = getCurrentObservations(ObsTrgCrossVisibilityMat)
% GETCURRENTOBSERVATIONS List of (observer, target) pairs at one step.
%
%   pairs = getCurrentObservations(V) converts the observer-target
%   visibility matrix V (S,M) of one step into a (K,2) list of [observer,
%   target] indices, in column-major order.
    nonZeroIndexesObs = find(ObsTrgCrossVisibilityMat == 1);
    nObs = size(ObsTrgCrossVisibilityMat, 1);
    obsID = mod(nonZeroIndexesObs, nObs);
    obsID(obsID == 0) = nObs;
    trgID = 1 + (nonZeroIndexesObs - obsID) / nObs;
    currentObservations = [obsID, trgID];
end