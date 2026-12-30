function angleRad = convertArcsecToRad(angleArcsec)
% CONVERTARCSECTORAD Arcseconds to radians (1 rad = 206265 arcsec).
%
%   angleRad = convertArcsecToRad(angleArcsec)
%
%   See also convertRadToArcsec.
    angleRad = angleArcsec / 206265;
end