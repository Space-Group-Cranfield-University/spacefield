function filterParameters = getStandardParametersUKF()
% GETSTANDARDPARAMETERSUKF Default UKF parameters.
%
%   p = getStandardParametersUKF() returns alpha = 0.05, beta = 2,
%   kappa = 0, jitter 1e-12 and error thresholds 10 km / 0.01 km/s.
%
%   Notes:
%     Values around 1e-3 are also common for alpha in the literature.
    filterParameters.alpha = 0.05;
    filterParameters.beta = 2;
    filterParameters.kappa = 0;
    filterParameters.jitter = 1e-12;
    filterParameters.rThreshold = 10;
    filterParameters.vThreshold = filterParameters.rThreshold / 1000;
end