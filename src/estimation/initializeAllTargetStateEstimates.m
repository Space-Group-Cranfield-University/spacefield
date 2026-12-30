function TRG = initializeAllTargetStateEstimates(TRG, timeVec, P_0)
% INITIALIZEALLTARGETSTATEESTIMATES Initial estimates and covariances.
%
%   TRG = initializeAllTargetStateEstimates(TRG, timeVec) sets, for every
%   target, .xMatEst (N,6) with row 1 equal to the true initial state plus
%   noise of 1 km / 1 m/s per axis, and .P (6,6,N) with P(:,:,1) diagonal.
%   TRG = initializeAllTargetStateEstimates(TRG, timeVec, P_0) uses P_0.
    sigma_r = 1;
    sigma_v = sigma_r / 1000;
    if nargin < 3
        P_0 = diag( ...
            [sigma_r^2, sigma_r^2, sigma_r^2, ...
            sigma_v^2, sigma_v^2, sigma_v^2]);
    end
    for k = 1:size(TRG, 2)
        TRG(k).xMatEst = zeros(size(timeVec, 2), 6);
        TRG(k).P = zeros(6, 6, size(timeVec, 2));
        dx = sampleNoiseFromCovariance(P_0);
        TRG(k).xMatEst(1, :) = TRG(k).x0' + dx';
        TRG(k).P(:,:,1) = P_0;
    end
end