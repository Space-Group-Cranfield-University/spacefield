function y = getRadarMeasurement(xTrg, xObs, SensorParameters)
% GETRADARMEASUREMENT Range, optional range rate, azimuth and elevation of a target.
%
%   y = getRadarMeasurement(xTrg, xObs, SensorParameters)
%
%   Azimuth and elevation are taken in the observer LVLH frame
%   (getOpticalMeasurement); for a ground site its z axis points down.
%
%   Inputs:
%     xTrg, xObs       - (6,1) ECI states [km, km/s]
%     SensorParameters - struct with isDoppler
%
%   Outputs:
%     y - (4,1) [range km; range rate km/s; az; el rad] if isDoppler,
%         otherwise (3,1) [range km; az; el rad]
%
%   See also getOpticalMeasurement, getRadarMeasurementNoiseCovariance.
    rTrg = xTrg(1:3);
    rObs = xObs(1:3);
    vTrg = xTrg(4:6);
    vObs = xObs(4:6);
    dr = rTrg - rObs;
    dv = vTrg - vObs;
    AzEl = getOpticalMeasurement(xTrg, xObs);
    rho = norm(dr);
    rho_dot = dr' * dv / rho;
    if SensorParameters.isDoppler
        y = [rho; rho_dot; AzEl];
    else
        y = [rho; AzEl];
    end
end