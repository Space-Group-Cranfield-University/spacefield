function TRG = initializeAllTargetStateEstimates(TRG, timeVec, P_0)
% INITIALIZEALLTARGETSTATEESTIMATES Initial estimates and covariances.
%
%   TRG = initializeAllTargetStateEstimates(TRG, timeVec) sets, for every
%   target, .xMatEst (N,6) with row 1 equal to the true initial state plus
%   noise of 1 km / 1 m/s per axis, and .P (6,6,N) with P(:,:,1) diagonal.
%   TRG = initializeAllTargetStateEstimates(TRG, timeVec, P_0) uses P_0.
    arguments
        TRG
        timeVec
        P_0 = diag([1, 1, 1, 1e-3, 1e-3, 1e-3].^2)  % 1 km, 1 m/s
    end
    validateTargets(TRG, [], "x0");
    for k = 1:size(TRG, 2)
        TRG(k).xMatEst = zeros(size(timeVec, 2), 6);
        TRG(k).P = zeros(6, 6, size(timeVec, 2));
        dx = sampleNoiseFromCovariance(P_0);
        TRG(k).xMatEst(1, :) = TRG(k).x0' + dx';
        TRG(k).P(:,:,1) = P_0;
    end
end