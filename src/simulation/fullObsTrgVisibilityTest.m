function ObsTrgCrossVisibilityMat = fullObsTrgVisibilityTest...
            (timestep, OBS, TRG, dirSunMat)
% FULLOBSTRGVISIBILITYTEST Observer-target visibility matrix at one time step.
%
%   V = fullObsTrgVisibilityTest(timestep, OBS, TRG, dirSunMat) returns
%   V(k, j) = 1 when target j is visible to observer k at step `timestep`
%   (field of view along the current pointing, plus Sun, Earth and
%   photometric conditions of isTargetVisibleToObserver_FOV).
%
%   Inputs:
%     timestep  - (1,1) index into the time grid
%     OBS       - (1,S) observers with .xMat, .pointingMat, .pointingFrame,
%                 .SensorParameters (one or more sensors)
%     TRG       - (1,M) targets with .xMat and .D_t
%     dirSunMat - (N,3) unit Sun direction in ECI per step
%
%   Outputs:
%     V - (S,M) visibility matrix (0/1)
%
%   History:
%     Until 2026-12-30 the last sensor of an observer overwrote the result of
%     the others; now any sensor makes the target visible.
%     2026-12-31: all targets tested at once (same results).
%
%   See also isTargetVisibleToObserver_FOV, computeVisibilityMatrixFOR,
%   getPointingDirectionInECI.
    dirSun = dirSunMat(timestep, :)';
    ObsTrgCrossVisibilityMat = zeros(size(OBS, 2), size(TRG, 2));
    rTrgMat = getTargetPositionMatrix(TRG, timestep);
    D_t = [TRG.D_t]';
    for k = 1:size(OBS, 2)
        rObs = OBS(k).xMat(timestep, 1:3);
        dirPointing = getPointingDirectionInECI(OBS(k), timestep);
        dr = rTrgMat - rObs;
        distance = vecnorm(dr, 2, 2);
        for m = 1:size(OBS(k).SensorParameters, 2)
            SP = OBS(k).SensorParameters(m);
            if ~isfield(SP, "pointingDirBody")
                SP.pointingDirBody = [0 0]';
            end
            boresight = getCompletePointingDirection(dirPointing, SP.pointingDirBody);
            inFOV = find(acos(dr * boresight ./ distance) < SP.halfFOV);
            if ~isempty(inFOV)
                isVisible = computeVisibilityMatrixFOR(rTrgMat(inFOV, :), rObs, dirSun, D_t(inFOV), SP);
                ObsTrgCrossVisibilityMat(k, inFOV(isVisible)) = 1;
            end
        end
    end
end