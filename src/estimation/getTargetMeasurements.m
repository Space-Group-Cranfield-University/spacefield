function [y, h, R, isAngle] = getTargetMeasurements(timestep, kTarget, TRG, OBS, ObsTrgCrossVisibilityMat)
% GETTARGETMEASUREMENTS Stacked measurements of one target from all observers.
%
%   [y, h, R, isAngle] = getTargetMeasurements(timestep, k, TRG, OBS, V) returns the
%   noisy measurements of target k from every observer that sees it
%   (optical: two angles; radar: range, (range rate,) two angles), the
%   stacked measurement function, the block-diagonal noise covariance and
%   a logical vector marking the angles in y (the last two elements of
%   every sensor).
%
%   Notes:
%     The header of the original file called it deprecated, but it is the
%     function used by updateAllTargetStates.
    y = [];
    h = @(x) [];
    R = [];
    isAngle = false(0, 1);
    for kSensor = 1:size(OBS, 2)
        if ObsTrgCrossVisibilityMat(kSensor, kTarget)
            if OBS(kSensor).SensorParameters.sensorType == "optical"
                hTemp = @(x) getOpticalMeasurement(x, OBS(kSensor).xMat(timestep, :)');
                R_temp = getOpticalMeasurementNoiseCovariance(OBS(kSensor).SensorParameters);
            elseif OBS(kSensor).SensorParameters.sensorType == "radar"
                hTemp = @(x) getRadarMeasurement...
                    (x, OBS(kSensor).xMat(timestep, :)', OBS(kSensor).SensorParameters);
                R_temp = ...
                    getRadarMeasurementNoiseCovariance...
                    (TRG(kTarget).xMat(timestep, :)', ...
                    OBS(kSensor).xMat(timestep, :)', ...
                    TRG(kTarget).D_t, OBS(kSensor).SensorParameters);
            end
            y = [y; getMeasurement(TRG(kTarget).xMat(timestep, :)', hTemp, R_temp)];
            h = @(x) [h(x); hTemp(x)];
            R = blkdiag(R, R_temp);
            isAngle = [isAngle; false(size(R_temp, 1) - 2, 1); true(2, 1)];
        end
    end
end

function [y, h, R] = getTargetMeasurementsSingle(timestep, kTarget, TRG, OBS, ObsTrgCrossVisibilityMat)
    R = getOpticalMeasurementNoiseCovariance(OBS(1).SensorParameters);
    N_sensors = sum(ObsTrgCrossVisibilityMat(:, kTarget));
    if N_sensors > 0
        R = R / N_sensors;
        h = @(x) getRaDecFromECI(x);
        y = getMeasurement(TRG(kTarget).xMat(timestep, :)', h, R);
    else
        y = [];
        h = @(x) [];
        R = [];
    end
end