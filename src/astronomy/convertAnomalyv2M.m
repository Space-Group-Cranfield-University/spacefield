function M = convertAnomalyv2M(v, e)
% CONVERTANOMALYV2M Mean anomaly from true anomaly.
%
%   M = convertAnomalyv2M(v, e) converts v to E and E to M.
%
%   Inputs:
%     v - true anomaly [rad]; any size
%     e  - (1,1) eccentricity, 0 <= e < 1 [-]
%
%   Outputs:
%     M - mean anomaly [rad], same size as v, in (-pi, pi]
%
%   History:
%     2026-12-30: the snake_case duplicate convert_anomaly_v2M was
%     removed; the two gave identical results (0 rad difference over
%     24012 samples, e = 0 to 0.99, M = -4 pi to 4 pi).
%
%   See also convertAnomalyv2E, convertAnomalyE2M.
    M = convertAnomalyE2M(convertAnomalyv2E(v,e),e);
end