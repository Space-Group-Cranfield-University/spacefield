function SNR = computeRadarSNR(dr, D_t, RadarParameters, CONST)
% COMPUTERADARSNR SNR [dB] of a target for a tracking or fence radar.
%
%   SNR = computeRadarSNR(dr, D_t) uses getStandardRadar (tracking).
%   SNR = computeRadarSNR(dr, D_t, RadarParameters, CONST)
%
%   Dispatches on RadarParameters.radarType with the integration time
%   RadarParameters.deltaT and caps the result at RadarParameters.maxSNR.
%
%   Inputs:
%     dr              - range [m]
%     D_t             - target size [m]
%     RadarParameters - struct (getStandardRadar)
%     CONST           - constants
%
%   Outputs:
%     SNR             - signal-to-noise ratio [dB]
%
%   History:
%     2026-12-30: the nargin checks were off by one, so a call with
%     three arguments (as from isScatteringWeak and
%     getRadarMeasurementNoiseCovariance) replaced the caller's radar with
%     the standard tracking radar. An unknown radarType now raises an
%     error.
%     2026-12-30: cap applied element-wise (dr and D_t may be arrays).
%
%   See also computeTrackingRadarSNR, computeFenceRadarSNR, isScatteringWeak.
    if nargin < 4
        CONST = initializeAstronomicalConstants;
    end
    if nargin < 3
        RadarParameters = getStandardRadar;
    end
    if RadarParameters.radarType == "tracking"
        SNR = computeTrackingRadarSNR(RadarParameters.deltaT, dr, D_t, RadarParameters, CONST);
    elseif RadarParameters.radarType == "fence"
        SNR = computeFenceRadarSNR(RadarParameters.deltaT, dr, D_t, RadarParameters, CONST);
    else
        error("spacefield:radar:unknownRadarType", ...
            "Unknown radarType ""%s"" (expected ""tracking"" or ""fence"").", RadarParameters.radarType);
    end
    SNR = min(SNR, RadarParameters.maxSNR);
end