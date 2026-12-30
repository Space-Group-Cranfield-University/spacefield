function angleArcsec = convertRadToArcsec(angleRad)
% CONVERTRADTOARCSEC Radians to arcseconds (1 rad = 206265 arcsec).
%
%   angleArcsec = convertRadToArcsec(angleRad)
%
%   See also convertArcsecToRad.
    angleArcsec = angleRad * 206265;
end