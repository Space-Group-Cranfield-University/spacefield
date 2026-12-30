function raDec = convertPositionToRaDec(r, twoPiFlag)
% CONVERTPOSITIONTORADEC Range, right ascension and declination of a position.
%
%   raDec = convertPositionToRaDec(r) returns ra in (-pi, pi].
%   raDec = convertPositionToRaDec(r, true) returns ra in [0, 2 pi).
%
%   Inputs:
%     r     - position vector (first three components used)
%
%   Outputs:
%     raDec - (3,1) [|r|; ra; dec] (dec in [-pi/2, pi/2], angles in rad)
%
%   See also convertRaDecToPosition, getRaDecFromECI.
    if nargin < 2
        twoPiFlag = 0;
    end
    x = r(1);
    y = r(2);
    z = r(3);
    rNorm = norm(r);
    dec = asin( z / rNorm );
    ra = atan2( y, x );
    if twoPiFlag && ra < 0
        ra = 2*pi - abs(ra);
    end
    raDec = [rNorm; ra ; dec];
end