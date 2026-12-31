function densityTable = getAtmosphericDensityTable()
% GETATMOSPHERICDENSITYTABLE Interpolant of the NRLMSISE-00 density in altitude and latitude.
%
%   T = getAtmosphericDensityTable() returns a griddedInterpolant;
%   exp(T(h, lat)) is the density [kg/m^3] at altitude h [km] and
%   geocentric latitude lat [deg]. The table is computed at the first call
%   (about 0.5 s) and kept in memory, once per MATLAB process.
%
%   Assumptions:
%     Same fixed conditions as getAtmosphericDensity(x, "NRLMSIS-00"):
%     1 January 2025, 0 s UT, longitude 0, default solar and geomagnetic
%     activity. Needs the Aerospace Toolbox.
%
%   Accuracy:
%     Spline interpolation of log(density) on a 2 km x 1 deg grid, altitude
%     80 to 802 km: relative error below 1e-5 between 200 and 800 km (see
%     ForceModelTest). Do not evaluate it outside the grid.
%
%   See also getAtmosphericDensity, atmosnrlmsise00.
    persistent cachedTable
    if isempty(cachedTable)
        [altitude_km, latitude_deg] = ndgrid(80:2:802, -90:1:90);
        n = numel(altitude_km);
        % atmosnrlmsise00 warns about default solar activity: silence it here only.
        warningState = warning('off', 'all');
        restoreWarnings = onCleanup(@() warning(warningState)); %#ok<NASGU>
        [~, rho] = atmosnrlmsise00(altitude_km(:) * 1e3, latitude_deg(:), zeros(n, 1), ...
            2025 * ones(n, 1), ones(n, 1), zeros(n, 1));
        cachedTable = griddedInterpolant(altitude_km, latitude_deg, ...
            reshape(log(rho(:, 6)), size(altitude_km)), "spline");
    end
    densityTable = cachedTable;
end
