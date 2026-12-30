function X = getSigmaPointsUKF(xPrev, P_prev, filterParameters)
% GETSIGMAPOINTSUKF Symmetric sigma-point set of the unscented transform.
%
%   X = getSigmaPointsUKF(x, P, filterParameters) returns the 2d+1 points
%   [x, x + k*S, x - k*S] with k = sqrt(d + lambda) and S a square root of P.
%
%   Known issues:
%     S is the upper Cholesky factor (P = S'*S) used by columns, which
%     reproduces S*S' instead of P when P has correlations.
    S_prev = chol(P_prev);
    d = size(xPrev, 1);
    lambda = filterParameters.lambda;
    k = sqrt(d+lambda);
    X = [xPrev, xPrev + k*S_prev, xPrev - k*S_prev];
end