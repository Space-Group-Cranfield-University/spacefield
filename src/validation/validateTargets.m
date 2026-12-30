function validateTargets(TRG, nSteps, requiredFields)
% VALIDATETARGETS Check a target struct array before using it.
%
%   validateTargets(TRG, nSteps, requiredFields) raises an error naming the
%   field and the element when a required field is missing, empty or of the
%   wrong size. nSteps = [] skips the check on the number of time steps.
%
%   Target fields (one struct per object):
%     Description (constant)
%       kep     (6,1) a [km], e, i, RAAN, AoP, true anomaly [rad]
%       a       (1,1) semi-major axis [km]
%       x0      (6,1) initial ECI state [km, km/s]
%       D_t     (1,1) size [m]
%     Trajectory (set by propagateTargetPopulation)
%       xMat    (N,6) true ECI states [km, km/s], one row per time step
%     Estimate (row 1 set by initializeAllTargetStateEstimates)
%       xMatEst (N,6) estimated states [km, km/s]
%       P       (6,6,N) covariances
%
%   Errors: as validateObservers.
%
%   See also validateObservers, simulateNetwork.
    arguments
        TRG
        nSteps
        requiredFields (1,:) string
    end
    sizes = struct("kep", [6, NaN], "a", [1, 1], "x0", [6, NaN], "D_t", [1, 1], ...
        "xMat", [NaN, 6], "xMatEst", [NaN, 6], "P", [6, 6]);
    checkStructFields("TRG", TRG, requiredFields, sizes);
    if ~isempty(nSteps)
        for name = intersect(requiredFields, ["xMat", "xMatEst"])
            checkNumberOfSteps("TRG", TRG, name, nSteps);
        end
    end
end
