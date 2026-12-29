function E_rad = convert_anomaly_M2E(M_rad, e)
% CONVERT_ANOMALY_M2E Eccentric anomaly from mean anomaly (Kepler's equation).
%
%   E_rad = convert_anomaly_M2E(M_rad, e)
%
%   Inputs:
%     M_rad - mean anomaly, any size [rad]
%     e     - eccentricity, scalar, 0 <= e < 1 [-]
%
%   Outputs:
%     E_rad - eccentric anomaly, same size as M_rad [rad]
%
%   Assumptions:
%     Elliptic orbit. M is reduced to [0, 2*pi) and the same multiple of
%     2*pi is added back to E, so E - M keeps the input's revolution count.
%     Solves E - e*sin(E) = M by Newton-Raphson, starting from E = M
%     (e < 0.8) or E = pi (e >= 0.8; converges monotonically on [0, 2*pi)).
%
%   Accuracy:
%     Iterates until the step is below 1e-14 rad; errors with identifier
%     spacefield:astronomy:keplerNotConverged after 50 iterations.
%
%   See also convert_anomaly_E2M, convert_anomaly_M2v.

    arguments
        M_rad double {mustBeReal, mustBeFinite}
        e (1,1) double {mustBeNonnegative, mustBeLessThan(e, 1)}
    end

    STEP_TOLERANCE_RAD = 1e-14;
    MAX_ITERATIONS = 50;

    revolutionOffset_rad = 2*pi * floor(M_rad / (2*pi));
    Mreduced_rad = M_rad - revolutionOffset_rad;

    if e < 0.8
        E_rad = Mreduced_rad;
    else
        E_rad = pi * ones(size(Mreduced_rad));
    end

    for iteration = 1:MAX_ITERATIONS
        step_rad = (E_rad - e*sin(E_rad) - Mreduced_rad) ./ (1 - e*cos(E_rad));
        E_rad = E_rad - step_rad;
        if all(abs(step_rad) < STEP_TOLERANCE_RAD, "all")
            E_rad = E_rad + revolutionOffset_rad;
            return
        end
    end
    error("spacefield:astronomy:keplerNotConverged", ...
        "Kepler's equation did not converge in %d iterations (e = %g).", ...
        MAX_ITERATIONS, e);
end
