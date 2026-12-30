function dirPointingFull = getCompletePointingDirection(dirPointing, pointingDirBody)
% GETCOMPLETEPOINTINGDIRECTION Sensor boresight from spacecraft pointing and body offset.
%
%   d = getCompletePointingDirection(dirPointing, pointingDirBody) rotates
%   the sensor direction given in the body frame (azimuth and elevation of
%   pointingDirBody) by the spacecraft pointing direction dirPointing.
%
%   Inputs:
%     dirPointing     - (3,1) unit spacecraft pointing direction
%     pointingDirBody - (2,1) sensor [azimuth; elevation] in the body frame [rad]
%
%   Outputs:
%     d - (3,1) unit sensor direction, same frame as dirPointing
%
%   History:
%     Until 2026-12-30 azimuth and elevation were read from elements 1 and 2
%     of [r; ra; dec] (introduced in df0e215): with a zero offset
%     the result was not dirPointing.
    pointingVectorBody = convertRaDecToPosition([1, pointingDirBody']');
    pointingAngles = convertPositionToRaDec(dirPointing);
    % pointingAngles = [r; azimuth; elevation]
    DCM_BODY2LOCAL_Y = getRotationMatrix_Y(pointingAngles(3))';
    DCM_BODY2LOCAL_Z = getRotationMatrix_Z(pointingAngles(2));
    dirPointingFull = DCM_BODY2LOCAL_Z * DCM_BODY2LOCAL_Y * pointingVectorBody;
end