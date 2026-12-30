function TRG = checkThresholds(timestep, kTarget, TRG, filterParameters)
% CHECKTHRESHOLDS Clip the estimation error of one target.
%
%   TRG = checkThresholds(timestep, k, TRG) limits each component of the
%   estimation error at `timestep` to rThreshold (position, 10 km) and
%   vThreshold (velocity, 0.01 km/s), using the true state.
%   TRG = checkThresholds(timestep, k, TRG, filterParameters) uses the given
%   thresholds.
%
%   Notes:
%     Models the support of an existing catalogue: the error
%     never grows beyond the thresholds. Uses the truth by design.
    arguments
        timestep
        kTarget
        TRG
        filterParameters = getStandardParametersUKF
    end
    EE = TRG(kTarget).xMatEst(timestep, :) - TRG(kTarget).xMat(timestep, :);
    for k = 1:3
        if abs(EE(k)) > filterParameters.rThreshold
            EE(k) = sign(EE(k)) * filterParameters.rThreshold;
        end
    end
    for k = 4:6
        if abs(EE(k)) > filterParameters.vThreshold
            EE(k) = sign(EE(k)) * filterParameters.vThreshold;
        end
    end
    TRG(kTarget).xMatEst(timestep, :) = TRG(kTarget).xMat(timestep, :) + EE;
end