function TRG = updateAllTargetStates(timestep, deltaT, TRG, OBS, ObsTrgCrossVisibilityMat)
% UPDATEALLTARGETSTATES UKF step for every target at one time step.
%
%   TRG = updateAllTargetStates(timestep, deltaT, TRG, OBS, V) gathers the
%   measurements of each target (getTargetMeasurements), runs
%   estimateTargetState and clips the error (checkThresholds).
    for kTarget = 1:size(TRG, 2)
        [y, h, R, isAngle] = getTargetMeasurements(timestep, kTarget, TRG, OBS, ObsTrgCrossVisibilityMat);
        TRG = estimateTargetState(deltaT, timestep, kTarget, TRG, y, h, R, isAngle);
        TRG = checkThresholds(timestep, kTarget, TRG);
    end
end