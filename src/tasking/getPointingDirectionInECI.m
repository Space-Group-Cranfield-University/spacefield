function dirPointing = getPointingDirectionInECI(currentObserver, timestep)
% GETPOINTINGDIRECTIONINECI Observer pointing direction in ECI at one step.
%
%   d = getPointingDirectionInECI(observer, timestep) converts
%   observer.pointingMat(timestep, :) from observer.pointingFrame ("Local",
%   "LVLH" or anything else meaning ECI) to ECI. timestep defaults to 1.
%
%   Inputs:
%     observer - struct with .pointingMat (N,3), .pointingFrame, .xMat (N,6)
%     timestep - (1,1) index
%
%   Outputs:
%     d - (3,1) unit pointing direction in ECI
%
%   See also getRotationMatrixLocalToLVLH, getRotationMatrixLVLHToECI.
    arguments
        currentObserver
        timestep = 1
    end
    pointingDir = currentObserver.pointingMat(timestep, :)';
    if strcmp(currentObserver.pointingFrame, "Local")
        DCM_1 = getRotationMatrixLocalToLVLH;
        DCM_2 = getRotationMatrixLVLHToECI(currentObserver.xMat(timestep, :)');
        DCM = DCM_2 * DCM_1;
    elseif strcmp(currentObserver.pointingFrame, "LVLH")
        DCM = getRotationMatrixLVLHToECI(currentObserver.xMat(timestep, :)');
    else
        DCM = eye(3);
    end
    dirPointing = DCM * pointingDir;
end