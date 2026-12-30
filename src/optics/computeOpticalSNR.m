function SNR = computeOpticalSNR(tau, deltaR, A_t, v_t, alpha, CAMERA, TRG_DATA, CONST)
% COMPUTEOPTICALSNR Signal-to-noise ratio of a target streak on a detector.
%
%   SNR = computeOpticalSNR(tau, deltaR, A_t) uses v_t = 1e4 m/s, alpha = 0,
%   getStandardCamera, getStandardTargetReflectivityData and the default
%   constants.
%   SNR = computeOpticalSNR(tau, deltaR, A_t, v_t, alpha, CAMERA, TRG_DATA, CONST)
%
%   The measurement is taken over [t_0, t_0 + tau]. The streak length is
%   capped at the detector diagonal (with a warning). For 10*log10(SNR) in
%   dB convert the result.
%
%   Inputs:
%     tau      - exposure time [s]
%     deltaR   - observer-target distance [m]
%     A_t      - target cross-section [m^2]
%     v_t      - apparent tangential velocity [m/s]
%     alpha    - phase angle [rad]
%     CAMERA   - camera struct (getStandardCamera and similar)
%     TRG_DATA - reflectivity data
%     CONST    - constants (H_SOLAR, H_PLANCK, NI_VISIBLE, LAMBDA_VISIBLE)
%
%   Outputs:
%     SNR      - signal-to-noise ratio (linear)
%
%   Known issues:
%     To check: when SNR exceeds
%     saturation/N - 1, with saturation = chi C n_p, it is replaced by
%     sqrt(saturation).
%
%   History:
%     2026-12-30: the long-streak warning has an ID and the excess
%     percentage is computed with the right operator precedence.
%
%   Reference:
%     Pineau D, Felicetti L (2023) Design of an optical system for a
%     multi-CubeSats debris surveillance mission. Acta Astronautica 210,
%     535-546.
%
%   See also computeTransmittedPower, computeOpticalSignal,
%   computeOpticalNoise, estimateStreakLengthWidth.
    if nargin < 8
        CONST = initializeAstronomicalConstants;
    end

    if nargin < 7
        TRG_DATA = getStandardTargetReflectivityData;
    end

    if nargin < 6
        CAMERA = getStandardCamera;
    end

    if nargin < 5
        alpha = 0;
    end

    if nargin < 4
        % average relative velocity in LEO is approx. 10 km/s
        v_t = 1e4;
    end

    H       = CONST.H_SOLAR;
    D       = CAMERA.D;
    Q       = CAMERA.Q;
    C       = CAMERA.C;
    chi     = CAMERA.saturation_threshold;
    P_t     = computeTransmittedPower(A_t, deltaR, alpha, D, H, TRG_DATA);
    S       = computeOpticalSignal(P_t, tau, Q, CONST);
    [L_st, W_st] = ...
            estimateStreakLengthWidth(deltaR, v_t, tau, CAMERA, CONST);
    % We check whether the streak is longer than what the detector
    % allows.
    if L_st > CAMERA.pixel_resolution * sqrt(2)
        exc = 100 * ( L_st - CAMERA.pixel_resolution * sqrt(2) ) / ( CAMERA.pixel_resolution * sqrt(2) );
        L_st = CAMERA.pixel_resolution * sqrt(2);
        warning("spacefield:optics:longStreak", "Long streak: exceeds the field of view by %.1f%%.", exc)
    end
    n_p = ceil( L_st * W_st );
    N       = computeOpticalNoise(n_p, S, tau, CAMERA);
    SNR     = S / N;
    saturation = chi * C * n_p;
    if SNR > ( saturation / N - 1 )
        %SNR = saturation / N - 1;
        %SNR = 1/ ( saturation / S - 1 );
        SNR = sqrt(saturation);
    end
end