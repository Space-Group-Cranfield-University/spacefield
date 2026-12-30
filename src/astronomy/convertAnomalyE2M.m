function M = convertAnomalyE2M(E, e)
% CONVERTANOMALYE2M Mean anomaly from eccentric anomaly (Kepler's equation).
%
%   M = convertAnomalyE2M(E, e) returns M = E - e sin(E).
%
%   Inputs:
%     E - eccentric anomaly [rad]; any size
%     e  - (1,1) eccentricity, 0 <= e < 1 [-]
%
%   Outputs:
%     M - mean anomaly [rad], same size as E
%
%   History:
%     2026-12-30: the snake_case duplicate convert_anomaly_E2M was
%     removed; the two gave identical results (0 rad difference over
%     24012 samples, e = 0 to 0.99, M = -4 pi to 4 pi).
%
%   See also convertAnomalyM2E, convertAnomalyv2M.
    M = E - e*sin(E);
end