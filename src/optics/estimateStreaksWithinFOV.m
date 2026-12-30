function N = estimateStreaksWithinFOV(CAMERA, tau, D_1, D_2, FOV, v_t, deltaRmax)
% ESTIMATESTREAKSWITHINFOV Expected number of streaks in the FOV per exposure.
%
%   N = estimateStreaksWithinFOV(CAMERA, tau) for target sizes 1 cm-10 m.
%   N = estimateStreaksWithinFOV(CAMERA, tau, D_1, D_2, FOV, v_t, deltaRmax)
%
%   A cumulative flux proportional to 1/D (1e-6/D) and
%   the maximum observable range from the limiting magnitude (phase angle
%   0) give the number of objects crossing the field of view during one
%   exposure. Valid for sizes between 1 mm and 10 m. Stochastic through
%   estimateLimitingMagnitude.
%
%   Inputs:
%     CAMERA    - camera struct
%     tau       - exposure time [s] (array allowed)
%     D_1, D_2  - size range [m], defaults 1e-2 and 10
%     FOV       - field of view [rad], default CAMERA.FOV_eq
%     v_t       - relative velocity parallel to the FOV plane [m/s],
%                 default 9500
%     deltaRmax - maximum range [m], default 4.2e7
%
%   Outputs:
%     N         - expected number of streaks per exposure
%
%   Known issues:
%     The limiting magnitude uses CAMERA.SNR_threshold, not a threshold
%     chosen by the caller.
%
%   History:
%     2026-12-30: D_1 and D_2 defaults are set separately (giving D_1
%     without D_2 used to fail).
%
%   See also estimateLimitingMagnitude.
    if nargin < 7
        deltaRmax = 42000000;
    end
    if nargin < 6
        v_t = 9500;
    end
    if nargin < 5
        FOV = CAMERA.FOV_eq;
    end
    if nargin < 4
        D_2 = 10;
    end
    if nargin < 3
        D_1 = 1e-2;
    end
    
    V_lim = estimateLimitingMagnitude(CAMERA, tau);
    K = ( 26.74 + V_lim + 2.5 * log10(computeMixedPhaseFunction(0)) ) / 5;
    D_sharp = 10^(-K + log10(deltaRmax));
    % disp('V_lim [m]: '+string(V_lim)+', D_sharp [m]: '+string(D_sharp))
    phi_1 = 10^( - 6 - log10(D_1) );
    phi_2 = 10^( - 6 - log10(D_2) );
    phi_sharp = 10^( - 6 - log10(D_sharp) );
    if D_sharp >= D_2
        N   = pi * (FOV / 2) * ...
            (   10^( -6 + 2 * K ) * ( D_2 - D_1 ) ...
                - ( v_t^2 .* tau.^2 ./ FOV^2 ) * ( phi_1 - phi_2 ) ...
            );
    elseif D_sharp > D_1
        N   = pi * (FOV / 2) * ...
            (   10^( -6 + 2 * K ) * ( D_sharp - D_1 ) ...
                - ( v_t^2 .* tau.^2 ./ FOV^2 ) * ( phi_1 - phi_2 ) ...
                + deltaRmax^2 * (phi_sharp - phi_2) ...
            );
    else
        N   = pi * (FOV / 2) * ...
            (   - ( v_t^2 .* tau.^2 ./ FOV^2 ) * ( phi_1 - phi_2 ) ...
                + deltaRmax^2 * (phi_sharp - phi_2) ...
            );
    end
    N = N/(86400 * 365) .* tau;
end