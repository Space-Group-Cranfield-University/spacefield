function v = convertAnomalyE2v(E, e)
% CONVERTANOMALYE2V Camel-case duplicate of convert_anomaly_E2v (same formula).
%
%   v = convertAnomalyE2v(E, e). Duplicate kept for existing callers
%   ; prefer convert_anomaly_E2v.
%
%   See also convert_anomaly_E2v.
    v = 2*atan(sqrt((1+e)/(1-e))*tan(E/2));
end