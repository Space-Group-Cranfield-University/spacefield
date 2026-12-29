function TRG = initializeSingleTarget(kep, D_t)
% INITIALIZESINGLETARGET Target structure from Keplerian elements and size.
%
%   TRG = initializeSingleTarget(kep, D_t)
%
%   Inputs:
%     kep - (6,1) Keplerian elements [a km, e, i, RAAN, AoP, true anomaly rad]
%     D_t - (1,1) target diameter [m]
%
%   Outputs:
%     TRG - structure with fields a, e, in, raan, aop, v (elements), kep,
%           x0 (6,1) initial ECI state [km, km/s] and D_t
%
%   See also sampleTargetPopulationFromCelestrak, propagateTargetPopulation.
    MU = initializeAstronomicalConstants().MU_E;
    TRG.a = kep(1);
    TRG.e = kep(2);
    TRG.in = kep(3);
    TRG.raan = kep(4);
    TRG.aop = kep(5);
    TRG.v = kep(6);
    TRG.kep = kep;
    TRG.x0 = convertKepToCart(TRG.kep, MU);
    TRG.D_t = D_t;
end