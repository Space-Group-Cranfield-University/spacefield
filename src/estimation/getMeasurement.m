function y = getMeasurement(x, h, R)
% GETMEASUREMENT Simulated noisy measurement.
%
%   y = getMeasurement(x, h, R) returns h(x) plus zero-mean Gaussian noise
%   with covariance R.
    n = sampleNoiseFromCovariance(R);
    y = h(x) + n;
end