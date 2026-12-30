function R = getRadarMeasurementNoiseCovariance(xTrg, xObs, D_t, SensorParameters)
% GETRADARMEASUREMENTNOISECOVARIANCE Radar measurement noise covariance.
%
%   R = getRadarMeasurementNoiseCovariance(xTrg, xObs, D_t, SensorParameters)
%   returns the diagonal covariance of [range; (range rate;) two angles],
%   with accuracies from getRadarAccuracy at the SNR of the target (or SNR
%   50 when SensorParameters.uncertaintySNRdependent is false).
%
%   Outputs:
%     R - (3,3) or (4,4) with Doppler [km^2, (km/s)^2, rad^2]
    dr = norm(xTrg(1:3) - xObs(1:3));
    if SensorParameters.uncertaintySNRdependent
        SNR = computeRadarSNR(1000*dr, D_t, SensorParameters);
        [sigma_r, sigma_v, sigma_theta] = getRadarAccuracy(SNR, SensorParameters);
    else
        [sigma_r, sigma_v, sigma_theta] = getRadarAccuracy(50, SensorParameters);
    end
    sigma_r = sigma_r / 1e3;
    sigma_v = sigma_v / 1e3;
    if SensorParameters.isDoppler
        R = diag([sigma_r^2; sigma_v^2; sigma_theta^2; sigma_theta^2]);
    else
        R = diag([sigma_r^2; sigma_theta^2; sigma_theta^2]);
    end
end