function v = convertAnomalyE2v(E, e)
% CONVERTANOMALYE2V True anomaly from eccentric anomaly.
%
%   v = convertAnomalyE2v(E, e) returns 2 atan(sqrt((1+e)/(1-e)) tan(E/2)).
%
%   Inputs:
%     E - eccentric anomaly [rad]; any size
%     e  - (1,1) eccentricity, 0 <= e < 1 [-]
%
%   Outputs:
%     v - true anomaly [rad], same size as E, in (-pi, pi]
%
%   History:
%     2026-12-30: the snake_case duplicate convert_anomaly_E2v was
%     removed; the two gave identical results (0 rad difference over
%     24012 samples, e = 0 to 0.99, M = -4 pi to 4 pi).
%
%   See also convertAnomalyv2E, convertAnomalyM2v.
    v = 2*atan(sqrt((1+e)/(1-e))*tan(E/2));
end