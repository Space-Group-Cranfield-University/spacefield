function rho = getAtmosphericDensity(x, densityModel, CONST)
% GETATMOSPHERICDENSITY Atmospheric density at a given ECI position.
%
%   rho = getAtmosphericDensity(x) uses the NRLMSISE-00 model.
%   rho = getAtmosphericDensity(x, densityModel, CONST) selects the model.
%
%   Inputs:
%     x            - (6,1) or (3,1) ECI state; only x(1:3) = r [km] is used
%     densityModel - "NRLMSIS-00" (default, needs Aerospace Toolbox),
%                    "NRLMSIS-00-table" (same model interpolated from
%                    getAtmosphericDensityTable, much faster),
%                    "ISA", "USStandard", or any other value for a simple
%                    exponential model rho = RHO_0 exp(-h / H_ATM)
%     CONST        - constants structure; uses R_E, RHO_0, H_ATM
%
%   Outputs:
%     rho          - (1,1) density [kg/m^3]
%
%   Assumptions:
%     Altitude h = |r| - R_E over a spherical Earth (R_E = 6371 km).
%     NRLMSIS-00: fixed date 1 January 2025, 0 s UT, longitude 0, default
%     solar and geomagnetic activity; latitude taken as geocentric
%     declination of r; rho = 1e-18 above 800 km.
%     "ISA" and "USStandard" are tropospheric formulas (h in metres, valid
%     up to 11 km); they raise spacefield:propagation:outsideTroposphere
%     above that.
%
%   History:
%     2026-12-30: ISA and USStandard now use h in metres (they used km)
%     and error above 11 km; ISA sea-level temperature 288.15 K (was
%     273.15 K). Warnings are silenced only around the NRLMSISE-00 call
%     and restored afterwards (the function used to turn off all warnings
%     for the whole MATLAB session).
%
%   See also getPerturbationDrag, getAtmosphericDensityTable, atmosnrlmsise00.
    % NRLMSIS-00 requires the Aerospace Toolbox
    arguments
        x
        densityModel = "NRLMSIS-00"
        CONST = initializeAstronomicalConstants
    end
    switch densityModel
        case "ISA"
            h_m = troposphereAltitude_m(x, CONST);
            rho = 101325 * exp(-0.00012 * h_m) / (287.05 * (288.15 - 0.0065 * h_m));
        case "USStandard"
            h_m = troposphereAltitude_m(x, CONST);
            rho = 1.225 * (1 - 0.0000225577 * h_m)^4.2561;
        case {"NRLMSIS-00", "NRLMSIS-00-table"}
            rNorm = norm(x(1:3));
            h = rNorm - CONST.R_E;
            lat = asin(x(3) / rNorm);
            if h < 800 && h >= 80 && densityModel == "NRLMSIS-00-table"
                densityTable = getAtmosphericDensityTable();
                rho = exp(densityTable(h, rad2deg(lat)));
            elseif h < 800
                % atmosnrlmsise00 warns about default solar activity at every
                % call: silence warnings here only and restore them on exit.
                warningState = warning('off', 'all');
                restoreWarnings = onCleanup(@() warning(warningState)); %#ok<NASGU>
                [~, rho] = atmosnrlmsise00(h * 1e3, rad2deg(lat), 0, 2025, 1, 0);
                rho = rho(6);
            else
                rho = 1e-18;
            end
        otherwise
            h = norm(x(1:3)) - CONST.R_E;
            rho = CONST.RHO_0 * exp(- h / CONST.H_ATM * 1e3);
    end
end

function h_m = troposphereAltitude_m(x, CONST)
% Altitude in metres for the tropospheric formulas (valid up to 11 km).
    h_m = (norm(x(1:3)) - CONST.R_E) * 1e3;
    if h_m > 11e3
        error("spacefield:propagation:outsideTroposphere", ...
            "ISA and USStandard formulas are valid up to 11 km (altitude %.1f km).", h_m / 1e3);
    end
end
