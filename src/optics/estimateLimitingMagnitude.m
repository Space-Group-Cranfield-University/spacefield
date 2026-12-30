function V_lim = estimateLimitingMagnitude(CAMERA, tau, SNR_threshold, N, N_s)
% ESTIMATELIMITINGMAGNITUDE Limiting magnitude of a camera by Monte Carlo.
%
%   V_lim = estimateLimitingMagnitude() uses getStandardCamera.
%   V_lim = estimateLimitingMagnitude(CAMERA, tau, SNR_threshold, N, N_s)
%
%   Samples N targets (distance 1e5-1e7 m, tangential velocity 1e2-1e3
%   m/s and size 1-10 cm, all log-uniform; phase angle uniform in [0, pi];
%   cross-section D_t^2), computes SNR and magnitude of each, and returns
%   the mean magnitude of the N_s samples whose SNR is closest to the
%   threshold. Uses rand: set rng for repeatable results.
%
%   Inputs:
%     CAMERA        - camera struct
%     tau           - exposure time [s], default CAMERA.tau
%     SNR_threshold - detection threshold (linear), default
%                     CAMERA.SNR_threshold
%     N             - number of samples, default 1e4
%     N_s           - samples averaged, default 20, N_s <= N
%
%   Outputs:
%     V_lim         - limiting magnitude
%
%   History:
%     2026-12-30: N and N_s defaults are set separately (giving N
%     without N_s used to fail), N_s > N raises an error, arrays are
%     preallocated. Results are unchanged for the same random stream.
%
%   See also computeOpticalSNR, computeApparentMagnitude.
    if nargin < 1
        CAMERA = getStandardCamera();
    end
    if nargin < 4
        N = 1e4;
    end
    if nargin < 5
        N_s = 20;
    end
    if N_s > N
        error("spacefield:optics:tooManySubsamples", ...
            "N_s (%d) must not exceed N (%d).", N_s, N);
    end
    if nargin < 3
        SNR_threshold = CAMERA.SNR_threshold;
    end
    if nargin < 2
        tau = CAMERA.tau;
    end
    deltaRvecExp = [5 7];
    D_tVecExp = [-2 -1];
    v_tVecExp = [2 3];
    sampleExp = @(p) 10.^(p(1) + rand*(p(2)-p(1)));
    
    SNR = zeros(1, N);
    V = zeros(1, N);
    dist = zeros(1, N);
    for k = 1:N
        deltaR = sampleExp(deltaRvecExp);
        v_t = sampleExp(v_tVecExp);
        D_t = sampleExp(D_tVecExp);
        A_t = D_t^2;
        alpha = rand*pi;
        SNR(k)  = computeOpticalSNR(tau, deltaR, A_t, v_t, alpha, CAMERA);
        V(k)    = computeApparentMagnitude(deltaR, A_t, alpha);
        dist(k) = abs(SNR(k) - SNR_threshold);
    end
    [~, index] = sort(dist);
    V = V(index);
    V_lim = mean(V(1:N_s));
end