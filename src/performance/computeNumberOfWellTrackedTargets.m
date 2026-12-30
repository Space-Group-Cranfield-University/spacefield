function [TRG, nWellTracked, nWellTrackedVec, isWellTrackedMat] = ...
            computeNumberOfWellTrackedTargets...
            (TRG, targetVisibilityMat, bestAvailableSensor, deltaT, minTrackLength)
% COMPUTENUMBEROFWELLTRACKEDTARGETS Targets whose orbit is maintained by tracking.
%
%   [TRG, n, nVec, isWT] = computeNumberOfWellTrackedTargets(TRG, visMat, bestSensor, deltaT, minTrackLength)
%   marks a target well tracked from the start of every track of at least
%   minTrackLength until half an orbital period after the track ends.
%
%   Inputs:
%     TRG            - (1,M) targets with .a [km]
%     visMat         - (M,N) number of observers seeing each target
%     bestSensor     - (M,N) string, best sensor type available ("radar",
%                      "optical")
%     deltaT         - (1,1) time step [s]
%     minTrackLength - (1,1) [s], default 4*deltaT
%
%   Outputs:
%     TRG  - targets with .track
%     n    - mean number of well-tracked targets after the first orbital
%            period (period of the last target)
%     nVec - (1,N) well-tracked targets per step
%     isWT - (M,N) 0/1
%
%   Notes:
%     Track length here is (samples) * deltaT; computeTrackQualityMetrics
%     uses (last - first) * deltaT.
%
%   Known issues:
%     The radar look-ahead reads bestSensor at the first step of the
%     track for every step; no effect while optical and radar look-ahead
%     times are equal (both half a period).
    if nargin < 5
        minTrackLength = 4 * deltaT;
    end
    TRG = extractTracksFromVisibilityMatrix(TRG, targetVisibilityMat);
    isWellTrackedMat = zeros(size(targetVisibilityMat));
    for k = 1:size(TRG, 2)
        T = computeOrbitalPeriod(TRG(k).a);
        timeAheadOptical = floor(0.5 * T / deltaT);
        timeAheadRadar = floor(0.5 * T / deltaT);
        for i = 1:size(TRG(k).track, 1)
            firstIndex = TRG(k).track(i, 1);
            lastIndex = TRG(k).track(i, 2);
            trackLength = ( 1 + lastIndex - firstIndex ) * deltaT;
            lastIndexOptical = lastIndex;
            lastIndexRadar = -1e9;
            for j = firstIndex:lastIndex
                bestSensor = bestAvailableSensor(k, firstIndex);
                if bestSensor == "radar"
                    lastIndexRadar = j;
                end
            end
            if trackLength >= minTrackLength
                lastIndexSupport = max(lastIndexOptical + timeAheadOptical, lastIndexRadar + timeAheadRadar);
                lastIndexSupport = min(lastIndexSupport, size(targetVisibilityMat, 2));
                isWellTrackedMat(k, firstIndex:lastIndexSupport) = 1;
            end
        end
    end
    T = computeOrbitalPeriod(TRG(k).a);
    timestep = floor(T / deltaT);
    nWellTrackedVec = sum(isWellTrackedMat, 1);
    nWellTracked = mean(nWellTrackedVec(timestep:end));
end