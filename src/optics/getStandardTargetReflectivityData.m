function TRG_DATA = getStandardTargetReflectivityData()
% GETSTANDARDTARGETREFLECTIVITYDATA Standard reflectivity of a space object.
%
%   TRG_DATA = getStandardTargetReflectivityData()
%
%   Outputs:
%     TRG_DATA - struct with
%                rho_B - Bond albedo, 0.2
%                k_m   - diffuse/specular mixing coefficient, 0.25 (low k_m
%                        means almost purely specular reflection)
%
%   References:
%     Clemens SD (2019) On-orbit resident space object (RSO) detection
%     using commercial grade star trackers.
%     Spiller D et al. (2020) On-orbit recognition of resident space
%     objects by using star trackers. Acta Astronautica 177, 478-496.
%
%   Written by: Antonio D'Anniballe
%   (c) Cranfield University, 2026
%
%   See also computeMixedPhaseFunction.
    TRG_DATA.rho_B = 0.2; % Target reflectivity (Bond albedo)
    TRG_DATA.k_m = 0.25; % Diffuse / specular mixing coefficient
end