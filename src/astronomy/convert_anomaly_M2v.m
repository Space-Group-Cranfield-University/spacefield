function v = convert_anomaly_M2v(M, e)
% CONVERT_ANOMALY_M2V True anomaly from mean anomaly.
%
%   v = convert_anomaly_M2v(M, e) solves Kepler's equation for E
%   (convert_anomaly_M2E) and converts E to v.
%
%   Inputs:
%     M - mean anomaly [rad]; any size
%     e  - (1,1) eccentricity, 0 <= e < 1 [-]
%
%   Outputs:
%     v - true anomaly [rad], same size as M, in (-pi, pi]
%
%   See also convert_anomaly_M2E, convert_anomaly_E2v.
    v = convert_anomaly_E2v(convert_anomaly_M2E(M, e), e);
end