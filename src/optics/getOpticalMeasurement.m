function AzEl = getOpticalMeasurement(xTrg, xObs)
% GETOPTICALMEASUREMENT Azimuth and elevation of a target in the observer LVLH frame.
%
%   AzEl = getOpticalMeasurement(xTrg, xObs)
%
%   Inputs:
%     xTrg - (6,1) target ECI state [km, km/s] (position used)
%     xObs - (6,1) observer ECI state [km, km/s]
%
%   Outputs:
%     AzEl - (2,1) [azimuth in (-pi, pi]; elevation in [-pi/2, pi/2]] [rad]
%
%   See also getRotationMatrixLVLHToECI, getTargetMeasurements.
    rTrg = xTrg(1:3);
    rObs = xObs(1:3);
    deltaR = rTrg - rObs;
    DCM = getRotationMatrixLVLHToECI(xObs);
    deltaR = DCM' * deltaR;
    Az = atan2(deltaR(2), deltaR(1));
    El = asin(deltaR(3) / norm(deltaR));
    AzEl = [Az; El];
end