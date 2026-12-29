function rho = getAtmosphericDensity(x, densityModel, CONST)
% GETATMOSPHERICDENSITY Atmospheric density at a given ECI position.
%
%   rho = getAtmosphericDensity(x) uses the NRLMSISE-00 model.
%   rho = getAtmosphericDensity(x, densityModel, CONST) selects the model.
%
%   Inputs:
%     x            - (6,1) or (3,1) ECI state; only x(1:3) = r [km] is used
%     densityModel - "NRLMSIS-00" (default, needs Aerospace Toolbox),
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
%
%   Known issues (see tests/README.md):
%     Turns off ALL warnings globally and does not restore them.
%     "ISA" and "USStandard" use h in km in formulas written for metres.
%
%   See also getPerturbationDrag, atmosnrlmsise00.
    warning('off', 'all') % Necessary to speed up density computation
    % May require Aerospace Toolbox
    if nargin < 2
        densityModel = "NRLMSIS-00";
    end
    if nargin < 3
        CONST = initializeAstronomicalConstants;
    end
    switch densityModel
        case "ISA"
            h = norm(x(1:3)) - CONST.R_E;
            rho = 101325 * exp(-0.00012 * h) / (287.05 * (273.15 - 0.0065 * h));
        case "USStandard"
            h = norm(x(1:3)) - CONST.R_E;
            rho = 1.225 * (1 - 0.0000225577 * h)^4.2561;
        case "NRLMSIS-00"
            rNorm = norm(x(1:3));
            h = rNorm - CONST.R_E;
            lat = asin(x(3) / rNorm);
            if h < 800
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
