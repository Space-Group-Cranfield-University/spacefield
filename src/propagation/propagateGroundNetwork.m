function GND = propagateGroundNetwork(timeVec, GND)
% PROPAGATEGROUNDNETWORK ECI states of Earth-fixed ground sensors over time.
%
%   GND = propagateGroundNetwork(timeVec, GND) rotates each site's ECEF
%   position into ECI and sets the velocity to omega_E x r.
%
%   Inputs:
%     timeVec - (1,N) simulation times [s]
%     GND     - (1,G) struct array with fields .r0_ECEF (3,1) site position
%               [km] and .t_0 (1,1) time at which ECEF and ECI coincide [s]
%
%   Outputs:
%     GND     - same struct array with field .xMat (N,6) ECI states
%               [km, km/s]
%
%   Assumptions:
%     Earth rotation about z only (see getRotationMatrixECEFToECI).
%
%   See also getRotationMatrixECEFToECI.
    OM = initializeAstronomicalConstants().OM_E;
    omVec = [0; 0; OM];
    for k = 1:size(GND, 2)
        for j = 1:size(timeVec, 2)
            DCM = getRotationMatrixECEFToECI(timeVec(j) - GND(k).t_0);
            r_ECI = DCM * GND(k).r0_ECEF;
            v_ECI = cross(omVec, r_ECI);
            GND(k).xMat(j, :) = [r_ECI', v_ECI'];
        end
    end
end