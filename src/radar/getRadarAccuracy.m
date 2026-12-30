function [sigma_r, sigma_v, sigma_theta] = getRadarAccuracy(SNR, RadarParameters, CONST)
% GETRADARACCURACY Range, range-rate and angle accuracy of a radar measurement.
%
%   [sigma_r, sigma_v, sigma_theta] = getRadarAccuracy(SNR) uses the
%   standard tracking radar.
%   [sigma_r, sigma_v, sigma_theta] = getRadarAccuracy(SNR, RadarParameters, CONST)
%
%   With the linear SNR and n_p integrated pulses (f_p deltaT for tracking,
%   deltaT/t_s for fence):
%     sigma_theta = theta_b / (1.5 sqrt(n_p SNR)) + bias(3),
%     sigma_r = sqrt(2) c/(2 B) / sqrt(SNR) + bias(1),
%     sigma_v = sqrt(6) lambda f_p/(2 n_p) / (2 pi sqrt(SNR)) + bias(2).
%
%   Inputs:
%     SNR             - signal-to-noise ratio [dB], default 1
%     RadarParameters - struct (getStandardRadar)
%     CONST           - constants (C)
%
%   Outputs:
%     sigma_r     - range accuracy [m]
%     sigma_v     - range-rate accuracy [m/s]
%     sigma_theta - angular accuracy [rad]
%
%   History:
%     2026-12-30: the nargin checks were off by one, so a call with two
%     arguments (as from getRadarMeasurementNoiseCovariance) replaced the
%     caller's radar with the standard tracking radar. An unknown radarType
%     now raises an error.
%
%   Reference:
%     MathWorks, Measurement accuracy, bias, and resolution.
%     https://www.mathworks.com/help/radar/ug/measurement-accuracy-bias-and-resolution.html
%
%   See also getRadarMeasurementNoiseCovariance, computeRadarSNR.
    if nargin < 3
        CONST = initializeAstronomicalConstants;
    end
    if nargin < 2
        RadarParameters = getStandardRadar("tracking");
    end
    if nargin < 1
        SNR = 1;
    end
    SNR = 10^(SNR / 10);
    theta_b = RadarParameters.theta_b;
    B = RadarParameters.B_r;
    lambda = RadarParameters.lambda;
    f_p = RadarParameters.f_p;
    bias = RadarParameters.bias;
    if nargin < 1
        n_p = 1;
    elseif RadarParameters.radarType == "tracking"
        n_p = f_p * RadarParameters.deltaT;
    elseif RadarParameters.radarType == "fence"
        n_p = RadarParameters.deltaT / RadarParameters.t_s;
    else
        error("spacefield:radar:unknownRadarType", ...
            "Unknown radarType ""%s"" (expected ""tracking"" or ""fence"").", RadarParameters.radarType);
    end
    sigma_theta = theta_b / (1.5 * sqrt(n_p * SNR)) + bias(3);
    delta_r = CONST.C / (2 * B);
    delta_v = lambda * f_p / (2 * n_p);
    sigma_r = sqrt(2) * delta_r / sqrt(SNR) + bias(1);
    sigma_v = sqrt(6) * delta_v / (2 * pi * sqrt(SNR)) + bias(2);
end