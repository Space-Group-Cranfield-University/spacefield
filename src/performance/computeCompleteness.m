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
%     cVec costs O(M N^2) (recomputed from scratch at every step).
    if nargin < 2
        completenessFold = 1;
    end
    completeness = computeCompletenessAtFixedTimestep...
        (targetVisibilityMat, completenessFold);
    for j = 1:size(targetVisibilityMat, 2)
        completenessVec(j) = computeCompletenessAtFixedTimestep...
            (targetVisibilityMat, completenessFold, j);
    end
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