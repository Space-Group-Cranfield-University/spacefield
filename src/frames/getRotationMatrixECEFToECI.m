function DCM = getRotationMatrixECEFToECI(time, CONST)
% GETROTATIONMATRIXECEFTOECI Rotation matrix from ECEF to ECI (Earth spin only).
%
%   DCM = getRotationMatrixECEFToECI(time) returns the 3x3 matrix that maps
%   a vector expressed in the Earth-centred Earth-fixed frame into the
%   Earth-centred inertial frame: v_ECI = DCM * v_ECEF.
%   DCM = getRotationMatrixECEFToECI(time, CONST) uses the constants
%   structure CONST instead of initializeAstronomicalConstants().
%
%   Inputs:
%     time  - (1,1) time since the epoch at which ECEF and ECI coincide [s]
%     CONST - constants structure; uses CONST.OM_E, Earth spin rate [rad/s]
%
%   Outputs:
%     DCM   - (3,3) rotation matrix ECEF -> ECI [-]
%
%   Assumptions:
%     Rotation about the z axis only at constant rate OM_E. Greenwich sidereal
%     angle is zero at time = 0. Precession, nutation and polar motion are
%     neglected.
%
%   See also getRotationMatrixLVLHToECI, propagateGroundNetwork.
    arguments
        time
        CONST = initializeAstronomicalConstants
    end
    OM = CONST.OM_E;
    theta = OM * time;
    while theta >= 2*pi
        theta = theta - 2*pi;
    end
    DCM = [ cos(theta), -sin(theta),0; 
            sin(theta), cos(theta), 0; 
            0,          0,          1 ];
end
