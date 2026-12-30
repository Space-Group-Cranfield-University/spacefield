function X = getSigmaPointsUKF(xPrev, P_prev, filterParameters)
% GETSIGMAPOINTSUKF Symmetric sigma-point set of the unscented transform.
%
%   X = getSigmaPointsUKF(x, P, filterParameters) returns the 2d+1 points
%   [x, x + k*S, x - k*S] with k = sqrt(d + lambda) and S a square root of P.
%
%   S is the lower Cholesky factor (P = S*S'). Until 2026-12-30 the upper
%   factor U (P = U'*U) was used by columns, which reproduces U*U' instead
%   of P when P has correlations.
    S_prev = chol(P_prev, "lower");  % P = S*S', columns are the spread directions
    d = size(xPrev, 1);
    lambda = filterParameters.lambda;
    k = sqrt(d+lambda);
    X = [xPrev, xPrev + k*S_prev, xPrev - k*S_prev];
end