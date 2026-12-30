function [L_st, W_st] = estimateStreakLengthWidth(deltaR, v_t, tau, CAMERA, CONST)
% ESTIMATESTREAKLENGTHWIDTH Streak length and width on the detector [pixels].
%
%   [L_st, W_st] = estimateStreakLengthWidth(deltaR, v_t, tau) uses
%   getStandardCamera and the default constants.
%   [L_st, W_st] = estimateStreakLengthWidth(deltaR, v_t, tau, CAMERA, CONST)
%
%   L_st = ceil(f v_t tau / (pixel_size deltaR)) and
%   W_st = ceil(2.44 lambda F / pixel_size) (Airy disc diameter).
%
%   Inputs:
%     deltaR - observer-target distance [m]
%     v_t    - apparent tangential velocity [m/s]
%     tau    - exposure time [s]
%     CAMERA - struct with f [m], pixel_size [m], F (focal ratio)
%     CONST  - constants (LAMBDA_VISIBLE [m])
%
%   Outputs:
%     L_st, W_st - streak length and width [pixels]
%
%   History:
%     2026-12-30: the default-constants call uses the canonical
%     initializeAstronomicalConstants (it called the initialise... wrapper,
%     which works; recorded as a failure on 2026-12-30 by mistake).
%
%   See also computeOpticalSNR.
    if nargin < 5
        lambda = initializeAstronomicalConstants().LAMBDA_VISIBLE;
    else
        lambda = CONST.LAMBDA_VISIBLE;
    end

    if nargin < 4
        CAMERA = getStandardCamera;
    end
    f = CAMERA.f;
    delta_p = CAMERA.pixel_size;
    F = CAMERA.F;
    L_st = ceil( f * v_t * tau / ( delta_p * deltaR ) );
    W_st = ceil( 2.44 * lambda * F / delta_p );
end