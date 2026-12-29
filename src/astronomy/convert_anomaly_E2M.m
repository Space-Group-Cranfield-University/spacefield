function M = convert_anomaly_E2M(E, e)
% CONVERT_ANOMALY_E2M Mean anomaly from eccentric anomaly (Kepler's equation).
%
%   M = convert_anomaly_E2M(E, e) returns M = E - e sin(E).
%
%   Inputs:
%     E - eccentric anomaly [rad]; any size
%     e  - (1,1) eccentricity, 0 <= e < 1 [-]
%
%   Outputs:
%     M - mean anomaly [rad], same size as E
%
%   See also convert_anomaly_M2E, convert_anomaly_v2M.
    M = E - e*sin(E);
end