function P_t = computeTransmittedPower(A_t, deltaR, alpha, D, H, TRG_DATA)
% COMPUTETRANSMITTEDPOWER Sunlight reflected by a target into an aperture.
%
%   P_t = computeTransmittedPower(A_t, deltaR, alpha) uses the standard
%   camera aperture, the solar constant and the standard reflectivity data.
%   P_t = computeTransmittedPower(A_t, deltaR, alpha, D, H, TRG_DATA)
%
%   P_t = H A_t Phi(alpha) pi D^2 / (4 deltaR^2).
%
%   Inputs:
%     A_t      - target cross-section [m^2]
%     deltaR   - observer-target distance [m]
%     alpha    - phase angle [rad]
%     D        - aperture diameter [m]
%     H        - solar irradiance [W/m^2]
%     TRG_DATA - reflectivity data
%
%   Outputs:
%     P_t      - received power [W]
%
%   See also computeMixedPhaseFunction, computeOpticalSignal.
    if nargin < 6
        Phi = computeMixedPhaseFunction(alpha);
    else
        Phi = computeMixedPhaseFunction(alpha, TRG_DATA);
    end

    if nargin < 5
        H = initializeAstronomicalConstants().H_SOLAR;
    end

    if nargin < 4
        D = getStandardCamera().D;
    end

    P_t = H * A_t * Phi * pi * D^2 / ( 4 * deltaR^2 );

end