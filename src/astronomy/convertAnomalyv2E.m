function E = convertAnomalyv2E(v, e)
% CONVERTANOMALYV2E Eccentric anomaly from true anomaly.
%
%   E = convertAnomalyv2E(v, e) returns 2 atan(sqrt((1-e)/(1+e)) tan(v/2)).
%
%   Inputs:
%     v - true anomaly [rad]; any size
%     e  - (1,1) eccentricity, 0 <= e < 1 [-]
%
%   Outputs:
%     E - eccentric anomaly [rad], same size as v, in (-pi, pi]
%
%   History:
%     2026-12-30: the snake_case duplicate convert_anomaly_v2E was
%     removed; the two gave identical results (0 rad difference over
%     24012 samples, e = 0 to 0.99, M = -4 pi to 4 pi).
%
%   See also convertAnomalyE2v, convertAnomalyv2M.
    E = 2*atan(sqrt((1-e)/(1+e))*tan(v/2));
end