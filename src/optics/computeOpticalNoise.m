function N = computeOpticalNoise(n_p, S, tau, CAMERA)
% COMPUTEOPTICALNOISE Noise of a streak measurement in electrons.
%
%   N = computeOpticalNoise(n_p, S, tau) uses getStandardCamera.
%   N = computeOpticalNoise(n_p, S, tau, CAMERA)
%
%   N = sqrt(S + n_p ((K + I_dark) tau + R_N^2)).
%
%   Inputs:
%     n_p    - number of pixels covered by the streak
%     S      - signal [electrons]
%     tau    - exposure time [s]
%     CAMERA - struct with K (sky count rate), I_dark (dark current)
%              [electrons/s/pixel] and R_N_sq (read noise squared)
%
%   Outputs:
%     N      - noise [electrons]
%
%   See also computeOpticalSNR, computeOpticalSignal.
    arguments
        n_p
        S
        tau
        CAMERA = getStandardCamera
    end
    K = CAMERA.K;
    I = CAMERA.I_dark;
    R_N_sq = CAMERA.R_N_sq;
    N = sqrt( S + n_p .* ( ( K + I ) .* tau + R_N_sq ) );
end