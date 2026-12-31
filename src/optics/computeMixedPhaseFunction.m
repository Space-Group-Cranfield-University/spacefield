function Phi = computeMixedPhaseFunction(alpha, TRG_DATA)
% COMPUTEMIXEDPHASEFUNCTION Mixed diffuse/specular sphere phase function.
%
%   Phi = computeMixedPhaseFunction(alpha) uses the standard reflectivity
%   data (getStandardTargetReflectivityData).
%   Phi = computeMixedPhaseFunction(alpha, TRG_DATA)
%
%   Phi = rho_B [ k_m 2/(3 pi^2) ((pi - alpha) cos(alpha) + sin(alpha))
%                 + (1 - k_m)/(4 pi) ]
%   (mixed diffuse-specular sphere). The model is meant to
%   hold on average for man-made space objects.
%
%   Inputs:
%     alpha    - phase angle [rad], 0 <= alpha <= pi (not checked; array
%                allowed)
%     TRG_DATA - struct with rho_B (Bond albedo) and k_m (diffuse fraction)
%
%   Outputs:
%     Phi      - phase function value
%
%   Notes:
%     Both terms integrate to one over the sphere of directions, so the
%     reflected fraction of the incident light is rho_B for every k_m.
%
%   History:
%     2026-12-31: specular term (1 - k_m)/(4 pi); it was (1 - k_m)/4, which
%     made targets 0.8 mag brighter at alpha = 0 for k_m = 0.25.
%
%   References:
%     Diffuse and specular brightness models applied to LEO satellites
%     (2026), arXiv 2603.21859, equations 6 to 8.
%
%   See also computeApparentMagnitude, computeTransmittedPower.
    arguments
        alpha
        TRG_DATA = getStandardTargetReflectivityData
    end
    % assert((alpha >= 0 && alpha <= pi), "Phase angle should be between 0 deg and 180 deg")
    rho     = TRG_DATA.rho_B;
    k       = TRG_DATA.k_m;
    K_1     = k * 2 / ( 3 * pi^2 );
    K_2     = ( 1 - k ) / ( 4 * pi );
    Phi     = rho * ...
            ( K_1 * ( ( pi - alpha ) .* cos(alpha) + sin(alpha) ) + K_2 );
end