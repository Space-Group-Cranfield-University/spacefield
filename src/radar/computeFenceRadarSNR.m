function SNR = computeFenceRadarSNR(deltaT, dr, D_t, RadarParameters, CONST)
% COMPUTEFENCERADARSNR SNR [dB] of a target crossing a fence (search) radar.
%
%   SNR = computeFenceRadarSNR(deltaT, dr, D_t) uses getStandardRadar("fence").
%   SNR = computeFenceRadarSNR(deltaT, dr, D_t, RadarParameters, CONST)
%
%   Search radar equation over the integration time deltaT (several scans
%   of the solid angle Om_s):
%     P_r = E_n P_av lambda^2 sigma deltaT / (16 pi^2 dr^4 Om_s),
%     N = k T B tau f_p,  SNR = 10 log10(P_r/N) + G + 4 F - N_f - L_s.
%
%   Inputs:
%     deltaT          - integration time [s]
%     dr              - range [m]
%     D_t             - target size [m]; radar cross-section sigma = D_t^2
%     RadarParameters - struct (getStandardRadar): P_av [W], f_p [Hz],
%                       G [dB], lambda [m], E_n, F [dB], tau [s], N_f [dB],
%                       T [K], B_r [Hz], L_s [dB], Om_s [sr]
%     CONST           - constants (K_B)
%
%   Outputs:
%     SNR             - signal-to-noise ratio [dB]
%
%   Known issues:
%     The noise term
%     k T B tau f_p has no pulse-compression gain (B tau = 500 here), so
%     the SNR is conservative.
%
%   History:
%     2026-12-30: element-wise in dr and D_t (scalar results unchanged).
%
%   See also computeRadarSNR, computeTrackingRadarSNR, getStandardRadar.
    arguments
        deltaT
        dr
        D_t
        RadarParameters = getStandardRadar("fence")
        CONST = initializeAstronomicalConstants
    end
    P_av = RadarParameters.P_av;
    f_p = RadarParameters.f_p;
    G = RadarParameters.G; % dB
    lambda = RadarParameters.lambda;
    E_n = RadarParameters.E_n;
    F = RadarParameters.F; % dB
    tau = RadarParameters.tau;
    N_f = RadarParameters.N_f; % dB
    T = RadarParameters.T;
    B = RadarParameters.B_r;
    L_s = RadarParameters.L_s; % dB
    Om_s = RadarParameters.Om_s;
    sigma = D_t.^2;
    k = CONST.K_B;
    % I use deltaT instead of t_s as I do multiple scans over a given
    % interval
    P_r = E_n * P_av * lambda^2 * sigma * deltaT ./ (16*pi^2 * dr.^4 * Om_s);
    N = k * T * B * tau * f_p;
    SNR = P_r / N;
    SNR = 10*log10(SNR) + G + 4*F - N_f - L_s;

end