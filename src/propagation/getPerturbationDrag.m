function a = getPerturbationDrag(x, B, densityModel, CONST)
% GETPERTURBATIONDRAG Atmospheric drag acceleration.
%
%   a = getPerturbationDrag(x) uses B = 0.01 m^2/kg and NRLMSISE-00.
%   a = getPerturbationDrag(x, B, densityModel, CONST)
%
%   Inputs:
%     x            - (6,1) ECI state [r; v] [km, km/s]
%     B            - (1,1) ballistic coefficient Cd*A/m [m^2/kg]
%     densityModel - see getAtmosphericDensity
%     CONST        - constants structure
%
%   Outputs:
%     a            - (3,1) ECI drag acceleration [km/s^2]
%
%   Assumptions:
%     Atmosphere at rest in ECI: the velocity used is the inertial velocity,
%     not the velocity relative to the co-rotating atmosphere. The factor
%     1e3 converts B*rho*v^2 [m^2/kg * kg/m^3 * km^2/s^2] to km/s^2.
%
%   See also getAtmosphericDensity, buildAccelerationModel.
    if nargin < 4
        CONST = initializeAstronomicalConstants;
    end
    if nargin < 3
        densityModel = "NRLMSIS-00";
    end
    if nargin < 2
        B = 0.01;
    end
    rho = 1e3 * getAtmosphericDensity(x, densityModel, CONST);
    a = - 0.5 * B * rho * norm(x(4:6)) * x(4:6, 1);
end
