function raDec = getRaDecFromECI(x_ECI)
% GETRADECFROMECI Right ascension and declination of an ECI position.
%
%   raDec = getRaDecFromECI(x_ECI)
%
%   Inputs:
%     x_ECI - (3,1) or (6,1) ECI vector (first three components used)
%
%   Outputs:
%     raDec - (2,1) [ra in [0, 2 pi); dec in [-pi/2, pi/2]] [rad]
%
%   History:
%     2026-12-30: ra = mod(atan2(y, x), 2 pi). The old formula gave
%     pi instead of 0 (and 2 pi instead of pi) when y = 0 exactly; other
%     values are unchanged.
%
%   See also convertPositionToRaDec.
    rNorm = norm(x_ECI(1:3));
    dec = asin(x_ECI(3)/rNorm);
    ra = mod(atan2(x_ECI(2), x_ECI(1)), 2*pi);
    raDec = [ra; dec];
end