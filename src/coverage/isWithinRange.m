function flag = isWithinRange(rObs, rTrg, deltaR)
% ISWITHINRANGE True if a target is within a given range of an observer.
%
%   flag = isWithinRange(rObs, rTrg, deltaR)
%
%   Inputs:
%     rObs, rTrg - (3,1) positions [km]
%     deltaR     - sensor range [km]
%
%   Outputs:
%     flag       - true if |rObs - rTrg| <= deltaR
    flag = norm(rObs - rTrg) <= deltaR;

end