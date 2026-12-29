function E = convert_anomaly_v2E(v, e)
% CONVERT_ANOMALY_V2E Eccentric anomaly from true anomaly.
%
%   E = convert_anomaly_v2E(v, e) returns 2 atan(sqrt((1-e)/(1+e)) tan(v/2)).
%
%   Inputs:
%     v - true anomaly [rad]; any size
%     e  - (1,1) eccentricity, 0 <= e < 1 [-]
%
%   Outputs:
%     E - eccentric anomaly [rad], same size as v, in (-pi, pi]
%
%   See also convert_anomaly_E2v, convert_anomaly_v2M.
    E = 2*atan(sqrt((1-e)/(1+e))*tan(v/2));
end