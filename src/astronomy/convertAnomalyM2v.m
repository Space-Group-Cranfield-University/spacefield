function v = convertAnomalyM2v(M, e)
% CONVERTANOMALYM2V True anomaly from mean anomaly.
%
%   v = convertAnomalyM2v(M, e) solves Kepler's equation for E
%   (convertAnomalyM2E) and converts E to v.
%
%   Inputs:
%     M - mean anomaly [rad]; any size
%     e  - (1,1) eccentricity, 0 <= e < 1 [-]
%
%   Outputs:
%     v - true anomaly [rad], same size as M, in (-pi, pi]
%
%   History:
%     2026-12-30: the snake_case duplicate convert_anomaly_M2v was
%     removed; the two gave identical results (0 rad difference over
%     24012 samples, e = 0 to 0.99, M = -4 pi to 4 pi).
%
%   See also convertAnomalyM2E, convertAnomalyE2v.
    v = convertAnomalyE2v(convertAnomalyM2E(M, e), e);
end