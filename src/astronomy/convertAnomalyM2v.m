function v = convertAnomalyM2v(M, e)
% CONVERTANOMALYM2V Camel-case duplicate of convert_anomaly_M2v.
%
%   v = convertAnomalyM2v(M, e). Duplicate kept for existing callers
%   ; prefer convert_anomaly_M2v.
%
%   See also convert_anomaly_M2v, convert_anomaly_M2E.
    v = convertAnomalyE2v(convertAnomalyM2E(M, e), e);
end