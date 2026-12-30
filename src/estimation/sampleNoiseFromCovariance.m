function n = sampleNoiseFromCovariance(R)
% SAMPLENOISEFROMCOVARIANCE Zero-mean Gaussian sample.
%
%   n = sampleNoiseFromCovariance(R) returns a column sample with
%   covariance R (mvnrnd, Statistics and Machine Learning Toolbox).
    n = mvnrnd(zeros(size(R,1), 1), R);
    n = n';
end