function v = convert_anomaly_E2v(E, e)
% CONVERT_ANOMALY_E2V True anomaly from eccentric anomaly.
%
%   v = convert_anomaly_E2v(E, e) returns 2 atan(sqrt((1+e)/(1-e)) tan(E/2)).
%
%   Inputs:
%     E - eccentric anomaly [rad]; any size
%     e  - (1,1) eccentricity, 0 <= e < 1 [-]
%
%   Outputs:
%     v - true anomaly [rad], same size as E, in (-pi, pi]
%
%   See also convert_anomaly_v2E, convert_anomaly_M2v.
    v = 2*atan(sqrt((1+e)/(1-e))*tan(E/2));
end