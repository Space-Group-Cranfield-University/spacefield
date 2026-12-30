function [wMeanVec, wCovVec, filterParameters] = getWeightsUKF(d, filterParameters)
% GETWEIGHTSUKF Mean and covariance weights of the unscented transform.
%
%   [wMean, wCov, p] = getWeightsUKF(d, p) returns the 2d+1 weights for
%   dimension d (default 6) and parameters p (default
%   getStandardParametersUKF), and p with lambda = alpha^2 (d + kappa) - d.
%
%   Notes:
%     For small alpha the weights sum to one only up to round-off.
    if nargin < 2
        filterParameters = getStandardParametersUKF;
    end
    if nargin < 1
        d = 6;
    end
    filterParameters.lambda     =  - d + filterParameters.alpha^2 * ...
                                (d + filterParameters.kappa);
    wMeanVec                    = zeros(2*d + 1, 1);
    wCovVec                     = zeros(2*d + 1, 1);
    wMeanVec(1)                 = filterParameters.lambda / ...
                                (d + filterParameters.lambda);
    wCovVec(1)                  = wMeanVec(1) + ...
                                (1 - filterParameters.alpha^2 ...
                                + filterParameters.beta);
    wMeanVec(2:end)             = 1 / (2* (d + filterParameters.lambda) );
    wCovVec(2:end)              = wMeanVec(2:end);
end