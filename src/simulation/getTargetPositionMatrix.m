function rTrgMat = getTargetPositionMatrix(TRG, timestep)
% GETTARGETPOSITIONMATRIX ECI positions of all targets at one time step.
%
%   rTrgMat = getTargetPositionMatrix(TRG, timestep)
%
%   Inputs:
%     TRG      - (1,M) targets with .xMat (N,6) [km, km/s]
%     timestep - (1,1) index into the time grid
%
%   Outputs:
%     rTrgMat  - (M,3) ECI positions [km]
%
%   See also fullObsTrgVisibilityTest, getConstellationPositionMatrix.
    nTrg = size(TRG, 2);
    rTrgMat = zeros(nTrg, 3);
    for k = 1:nTrg
        rTrgMat(k, :) = TRG(k).xMat(timestep, 1:3);
    end
end
