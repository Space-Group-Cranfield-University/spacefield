function Q = getProcessNoiseCovariance(deltaT, sigmaAcceleration)
% GETPROCESSNOISECOVARIANCE White-acceleration process noise covariance.
%
%   Q = getProcessNoiseCovariance(deltaT) returns the discrete process
%   noise of a white acceleration with standard deviation 5e-7 km/s^2
%   ("compatible with high LEO drag") over deltaT [s].
%   Q = getProcessNoiseCovariance(deltaT, sigmaAcceleration) sets the
%   standard deviation [km/s^2].
%
%   Outputs:
%     Q - (6,6) [km^2, km^2/s, km^2/s^2]
    if nargin < 2
        sigmaAcceleration = 5*1e-7; % compatible with high LEO drag
    end
    Q = sigmaAcceleration^2 * ...
        [deltaT^4*eye(3)/4, deltaT^3*eye(3)/2; ...
        deltaT^3*eye(3)/2, deltaT^2*eye(3)];
end