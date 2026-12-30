function V = computeApparentMagnitude(deltaR, A_t, alpha, TRG_DATA)
% COMPUTEAPPARENTMAGNITUDE Apparent visual magnitude of a sunlit target.
%
%   V = computeApparentMagnitude(deltaR, A_t) uses phase angle 0.
%   V = computeApparentMagnitude(deltaR, A_t, alpha, TRG_DATA)
%
%   V = -26.74 - 2.5 log10(A_t Phi(alpha)) + 5 log10(deltaR), with -26.74
%   the apparent magnitude of the Sun and Phi the mixed phase function.
%
%   Inputs:
%     deltaR   - observer-target distance [m] (array allowed)
%     A_t      - target cross-section [m^2]
%     alpha    - phase angle [rad], default 0
%     TRG_DATA - reflectivity data (getStandardTargetReflectivityData)
%
%   Outputs:
%     V        - apparent magnitude
%
%   History:
%     2026-12-30: element-wise product, so deltaR, A_t and alpha may be
%     arrays of the same size (scalar results unchanged).
%
%   See also computeMixedPhaseFunction, isScatteringWeak.
    if nargin < 4
        TRG_DATA = getStandardTargetReflectivityData;
    end
    if nargin < 3
        alpha = 0;
    end
    Phi = computeMixedPhaseFunction(alpha, TRG_DATA);
    V = - 26.74 - 2.5 * log10( A_t .* Phi ) + 5 * log10( deltaR );
end