function R = getOpticalMeasurementNoiseCovariance(SensorParameters)
% GETOPTICALMEASUREMENTNOISECOVARIANCE Angles-only measurement noise covariance.
%
%   R = getOpticalMeasurementNoiseCovariance(SensorParameters) returns
%   sigma^2 * eye(2) with SensorParameters.sigma the angular accuracy [rad].
    R = eye(2) * SensorParameters.sigma^2;
end