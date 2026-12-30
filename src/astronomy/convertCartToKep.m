function kep = convertCartToKep(y, mu)
% CONVERTCARTTOKEP Keplerian elements from an ECI Cartesian state.
%
%   kep = convertCartToKep(y) uses the Earth's mu.
%   kep = convertCartToKep(y, mu)
%
%   Inputs:
%     y   - (6,1) ECI state [r km; v km/s]
%     mu  - (1,1) gravitational parameter [km^3/s^2]
%
%   Outputs:
%     kep - (6,1) [a km, e, i, RAAN, AoP, true anomaly rad]; angles in
%           [0, 2 pi) except as noted below
%
%   Assumptions (singular orbits, thresholds 1e-15 on e and |N|):
%     Circular: AoP = 0 and the anomaly is the argument of latitude.
%     Equatorial: RAAN = 0 and AoP = longitude of perigee - true anomaly.
%     Circular and equatorial: true longitude returned as anomaly.
%     Zero radius or zero angular momentum raises an error
%     (spacefield:astronomy:zeroRadius, spacefield:astronomy:zeroAngularMomentum).
%
%   History:
%     2026-12-30: zero radius and zero angular momentum raise errors
%     (they printed a message and returned zeros); the singular-orbit
%     messages are no longer printed. The equatorial AoP and the
%     circular-orbit anomalies are wrapped to [0, 2 pi).
%     2026-12-30: orbits with perigee at a node no longer fail with
%     "Argument of perigee is not real" (rounding).
%
%   See also convertKepToCart.
    arguments
        y
        mu = initializeAstronomicalConstants().MU_E
    end
    % WARNING: Function does NOT handle singularity at i = 90 deg
    r = y(1:3,1);
    v = y(4:6,1);
    R_x = @(t) [1 0 0;
                0 cos(t) sin(t);
                0 -sin(t) cos(t)]; % rotation matrix around local x
    R_z = @(t) [cos(t) sin(t) 0;
                -sin(t) cos(t) 0;
                0 0 1]; % rotation matrix around local z
    if norm(r) < 1e-15
        error("spacefield:astronomy:zeroRadius", "convertCartToKep: zero position vector.");
    end
    a = inv(2/norm(r)-norm(v)^2/mu);
    h = cross(r,v);
    if norm(h) < 1e-15
        error("spacefield:astronomy:zeroAngularMomentum", ...
            "convertCartToKep: zero angular momentum (rectilinear motion).");
    end   
    i = acos(h(3)/norm(h));
    e_vect = cross(v,h)/mu - r/norm(r);
    e = norm(e_vect);
    N = cross([0 0 1], h);
    if e < 1e-15
        om = 0;
        if norm(N) < 1e-15
            OM = 0;
            theta = mod(atan2(r(2),r(1)), 2*pi);
            kep = [a; e; i; OM; om; theta];
            return
        end
        if N(2) < 0
            OM = 2*pi - acos(N(1)/norm(N));
        else
            OM = acos(N(1)/norm(N));
        end
        r_o = R_x(i)*R_z(OM)*r; % rotation into orbital frame
        theta = mod(atan2(r_o(2),r_o(1)), 2*pi);
        kep = [a; e; i; OM; om; theta];
        return
    end
    if r'*v < 0
        theta = 2*pi - real(acos(e_vect'*r/(e*norm(r))));
    else
        theta = real(acos(e_vect'*r/(e*norm(r))));
    end
    if norm(N) < 1e-15
        OM = 0;
        lon = atan2(r(2),r(1));
        om = mod(lon - theta, 2*pi);
        kep = [a;e;i;OM;om;theta];
        return
    end
    % Rounding can push the cosine just outside [-1, 1] when perigee is at a node.
    cosOm = min(max(N*e_vect/(e*norm(N)+eps), -1), 1);
    if e_vect(3) < 0
        om = 2*pi - acos(cosOm);
    else
        om = acos(cosOm);
    end
    if N(2) < 0
        OM = 2*pi - acos(N(1)/norm(N));
    else
        OM = acos(N(1)/norm(N));
    end
    kep = [a;e;i;OM;om;theta];
end