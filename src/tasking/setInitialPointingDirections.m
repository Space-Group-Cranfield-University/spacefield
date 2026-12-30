function OBS = setInitialPointingDirections(timeVec, OBS, raDec0, pointingFrame)
% SETINITIALPOINTINGDIRECTIONS Fixed initial pointing for all observers.
%
%   OBS = setInitialPointingDirections(timeVec, OBS) points every observer
%   along [1 0 0] of the "Local" frame for all steps.
%   OBS = setInitialPointingDirections(timeVec, OBS, raDec0, pointingFrame)
%   uses the direction with azimuth/elevation raDec0 [rad] in the given
%   frame ("Local", "LVLH" or "ECI").
%
%   The Local frame has z along the inward radial direction and x along
%   the positive orbit normal (LVLH convention).
%
%   Outputs:
%     OBS - observers with .pointingMat (N,3), .pointingAzElMat (N,2)
%           [rad] and .pointingFrame
    if nargin < 4
        pointingFrame = "Local";
    end
    if nargin < 3
        raDec0 = [0, 0]';
    end
    pointingDir = convertRaDecToPosition(1, raDec0(1), raDec0(2));
    for k = 1:size(OBS, 2)
        OBS(k).pointingMat = zeros(size(timeVec, 2), 3);
        OBS(k).pointingMat(:, 1) = pointingDir(1);
        OBS(k).pointingMat(:, 2) = pointingDir(2);
        OBS(k).pointingMat(:, 3) = pointingDir(3);
        OBS(k).pointingAzElMat = repmat(raDec0(:)', size(timeVec, 2), 1);
        OBS(k).pointingFrame = pointingFrame;
    end
end