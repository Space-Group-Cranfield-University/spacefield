function [completeness, completenessVec] = computeCompleteness(targetVisibilityMat, completenessFold)
% COMPUTECOMPLETENESS Fraction of (target, step) cells with observations.
%
%   [c, cVec] = computeCompleteness(targetVisibilityMat) returns the
%   fraction of entries of the visibility matrix that are >= 1, over the
%   whole run (c) and up to each step (cVec).
%   [...] = computeCompleteness(targetVisibilityMat, fold) counts entries
%   >= fold (number of simultaneous observers).
%
%   Inputs:
%     targetVisibilityMat - (M,N) number of observers seeing each target
%
%   Outputs:
%     c    - (1,1) completeness
%     cVec - (1,N) cumulative completeness
%
%   Notes:
%     cVec is a cumulative sum (O(M N)); until 2026-12-30 it was recomputed
%     from scratch at every step.
    if nargin < 2
        completenessFold = 1;
    end
    completeness = computeCompletenessAtFixedTimestep...
        (targetVisibilityMat, completenessFold);
    nSteps = size(targetVisibilityMat, 2);
    completenessVec = cumsum(sum(targetVisibilityMat >= completenessFold, 1)) ./ ...
        (size(targetVisibilityMat, 1) * (1:nSteps));
end

function completeness = ...
    computeCompletenessAtFixedTimestep(targetVisibilityMat, completenessFold, timestep)
    if nargin < 2
        completenessFold = 1;
    end
    if nargin < 3
        timestep = size(targetVisibilityMat, 2);
    end
    completeness = ...
        sum(sum(targetVisibilityMat(:, 1:timestep) >= completenessFold)) / ...
        numel(targetVisibilityMat(:, 1:timestep));
end