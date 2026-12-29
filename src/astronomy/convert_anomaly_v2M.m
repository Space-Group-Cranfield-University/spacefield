function M = convert_anomaly_v2M(v, e)
% CONVERT_ANOMALY_V2M Mean anomaly from true anomaly.
%
%   M = convert_anomaly_v2M(v, e) converts v to E and E to M.
%
%   Inputs:
%     v - true anomaly [rad]; any size
%     e  - (1,1) eccentricity, 0 <= e < 1 [-]
%
%   Outputs:
%     M - mean anomaly [rad], same size as v, in (-pi, pi]
%
%   See also convert_anomaly_v2E, convert_anomaly_E2M.
    M = convert_anomaly_E2M(convert_anomaly_v2E(v,e),e);
end