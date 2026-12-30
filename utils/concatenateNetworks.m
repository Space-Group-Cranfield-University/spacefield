function NETWORK = concatenateNetworks(GND, OPT)
% CONCATENATENETWORKS Join ground and orbital observers into one struct array.
%
%   NETWORK = concatenateNetworks(GND, OPT) removes the fields specific to
%   each kind (orbital elements and T from OPT; site fields from GND) so the
%   two arrays have the same fields, and returns [GND, OPT].
%
%   See also initializeGroundNetwork, initializeWalkerConstellation.
    OPT = rmfield(OPT, "a");
    OPT = rmfield(OPT, "e");
    OPT = rmfield(OPT, "in");
    OPT = rmfield(OPT, "raan");
    OPT = rmfield(OPT, "aop");
    OPT = rmfield(OPT, "v");
    OPT = rmfield(OPT, "kep");
    OPT = rmfield(OPT, "T");
    GND = rmfield(GND, "t_0");
    GND = rmfield(GND, "lonLat");
    GND = rmfield(GND, "r0_sph");
    GND = rmfield(GND, "r0_ECEF");
    GND = rmfield(GND, "r0_ECI");
    GND = rmfield(GND, "v0");
    NETWORK = [GND, OPT];
end