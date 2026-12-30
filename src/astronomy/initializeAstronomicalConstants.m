function Constants = initializeAstronomicalConstants()
% INITIALIZEASTRONOMICALCONSTANTS Structure of physical and astronomical constants.
%
%   CONST = initializeAstronomicalConstants() returns (alphabetical):
%     C              speed of light [m/s]
%     ECL            obliquity of the ecliptic, 23.4 deg [rad]
%     G_0            standard gravity [m/s^2]
%     H_ATM          atmosphere scale height [m]
%     H_PLANCK       Planck constant [J s]
%     H_SOLAR        solar constant [W/m^2]
%     J2             Earth J2, 1.082e-3 [-]
%     K_B            Boltzmann constant [J/K]
%     LAMBDA_VISIBLE mean visible wavelength [m]
%     M_S            apparent magnitude of the Sun [-]
%     MU_E           Earth gravitational parameter [km^3/s^2]
%     NI_VISIBLE     mean visible frequency [Hz]
%     OM_E           Earth spin rate, 2 pi / (23 h 56 min) [rad/s]
%     OM_S           Earth mean motion around the Sun [rad/s]
%     R_E            mean Earth radius [km]
%     R_E_NORAD      equatorial Earth radius used with J2 [km]
%     R_S            Sun-Earth distance, 1 AU [km]
%     RHO_NORAD      NORAD atmospheric density [kg/(m^2 R_E_NORAD)]
%     RHO_0          sea-level density [kg/m^3]
%
%   Notes:
%     Mixed units (km for orbital quantities, SI for physical constants).
%     OM_E uses 86160 s instead of the sidereal day 86164.1 s
%     (relative error 5e-5).
%

    persistent cached  % called in inner loops
    if ~isempty(cached)
        Constants = cached;
        return
    end

    % Units are km, kg, s, rad. Bstar is 1/Re and has std value 0.0002
    Constants.C = 299792458; % speed of light [m/s]
    Constants.ECL = deg2rad(23.4); % ecliptic angle [rad]
    Constants.G_0 = 9.80665; % standard Earth's gravity [m/s^2]
    Constants.H_ATM = 8.5*1e3; % atmosphere scale height [m]
    Constants.H_PLANCK = 6.62607015*1e-34; % Planck's constant [J*s]
    Constants.H_SOLAR = 1361; % Solar constant [W/m^2]
    Constants.J2 = 1.082e-3; % Earth's spherical harmonic degree 2 [-]

    % average wavelength visible light [m]
    Constants.LAMBDA_VISIBLE = 550*1e-9;

    % Earth's gravitational parameter [km^3/s^2]
    Constants.MU_E = 398600.5;

    % average frequency visible light [Hz]
    Constants.NI_VISIBLE = Constants.C / Constants.LAMBDA_VISIBLE;

    % Earth's rotation rate [rad/s]
    Constants.OM_E = 2*pi/(3600*23+60*56);

    % Earth's revolution rate around Sun [rad/s]
    Constants.OM_S = 2*pi/(3600*24*365+3600*6+60*9);

    Constants.R_E = 6371; % Average Earth radius [km]
    Constants.R_E_NORAD = 6378.135; % NORAD Earth radius [km]

    % Sun-Earth distance approximated with Earth heliocentric semi-major 
    % axis (circular orbit assumption) [km]
    Constants.R_S = 149598023;

    % NORAD atmospheric density [kg/(m^2*Re)]
    Constants.RHO_NORAD = 2.461e-5*6378.135;

    % International Standard Atmosphere dry air density at standard 
    % conditions [kg/m^3]
    Constants.RHO_0 = 1.225;

    Constants.M_S = -26.73;
    Constants.K_B = 1.3806503 * 1e-23;
    cached = Constants;

end