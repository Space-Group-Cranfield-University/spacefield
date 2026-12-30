function SNR = computeTrackingRadarSNR(deltaT, dr, D_t, RadarParameters, CONST)
% COMPUTETRACKINGRADARSNR SNR [dB] of a target held in a tracking radar beam.
%
%   SNR = computeTrackingRadarSNR(deltaT, dr, D_t) uses getStandardRadar("tracking").
%   SNR = computeTrackingRadarSNR(deltaT, dr, D_t, RadarParameters, CONST)
%
%   n_p = f_p deltaT pulses are integrated:
%     P_r = n_p E_n P_av lambda^2 sigma / ((4 pi)^3 dr^4),
%     N = k T B tau f_p,  SNR = 10 log10(P_r/N) + 2 G + 4 F - N_f - L_s.
%
%   Inputs:
%     deltaT          - integration time [s]
%     dr              - range [m]
%     D_t             - target size [m]; radar cross-section sigma = D_t^2
%     RadarParameters - struct (getStandardRadar)
%     CONST           - constants (K_B)
%
%   Outputs:
%     SNR             - signal-to-noise ratio [dB]
%
%   Known issues:
%     As in computeFenceRadarSNR, no pulse-compression gain in the
%     noise term (B tau = 1000 here).
%
%   Reference:
%     Development of the first Portuguese radar tracking sensor for space
%     debris. https://arxiv.org/abs/2102.10457
%
%   History:
%     2026-12-30: element-wise in dr and D_t (scalar results unchanged).
%
%   See also computeRadarSNR, getStandardRadar.
    arguments
        deltaT
        dr
        D_t
        RadarParameters = getStandardRadar("tracking")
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
    sigma = D_t.^2;
    k = CONST.K_B;
    n_p = f_p * deltaT;
    P_r = n_p * E_n * P_av * lambda^2 * sigma ./ ((4*pi)^3 * dr.^4);
    N = k * T * B * tau * f_p;
    SNR = P_r / N;
    SNR = 10*log10(SNR) + 2*G + 4*F - N_f - L_s;
end