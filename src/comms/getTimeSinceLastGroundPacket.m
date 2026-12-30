function timeSinceLastGroundPacket = getTimeSinceLastGroundPacket(timeVec, OBS, stationMat, OPTIONS, CONST)
% GETTIMESINCELASTGROUNDPACKET Data age on board each satellite (ground and relay links).
%
%   age = getTimeSinceLastGroundPacket(timeVec, OBS, stationMat, OPTIONS)
%   age = getTimeSinceLastGroundPacket(..., CONST)
%
%   At each step the age grows by deltaT and is reset to 0 when a ground
%   station sees the satellite above OPTIONS.minEl. With
%   OPTIONS.satToSatCommsEnabled, a satellite takes the smaller age of any
%   other satellite within OPTIONS.maxDistance whose link clears the Earth
%   (R = 6471 km).
%
%   Inputs:
%     timeVec    - (1,N) uniform times [s]
%     OBS        - (1,S) propagated satellites (.xMat (N,6))
%     stationMat - (G,2) station [longitude, latitude] [rad] (ECEF)
%     OPTIONS    - struct with minEl [rad], satToSatCommsEnabled,
%                  maxDistance [km]
%     CONST      - constants (R_E)
%
%   Outputs:
%     age        - (N,S) time since the last ground contact [s] (0 at the
%                  first step: contact assumed at t = 0)
%
%   Known issues:
%     Relays are applied in satellite order within a step, so a
%     multi-hop chain may need several steps (order-dependent).
%
%   See also getRotationMatrixECEFToECI, isAboveTheHorizon.
    arguments
        timeVec
        OBS
        stationMat
        OPTIONS
        CONST = initializeAstronomicalConstants
    end
    % Requires propagated observers and station locations
    deltaT = timeVec(2) - timeVec(1);
    timeSinceLastGroundPacket = zeros(size(timeVec, 2), size(OBS, 2));
    for j = 2:size(timeVec, 2)
        DCM = getRotationMatrixECEFToECI(timeVec(j));
        % Satellite-to-ground communication
        for k = 1:size(OBS, 2)
            timeSinceLastGroundPacket(j, k) = timeSinceLastGroundPacket(j-1, k) + deltaT;
            rObs = OBS(k).xMat(j, 1:3)';
            for i = 1:size(stationMat, 1)
                uECEF = convertRaDecToPosition([1; stationMat(i, 1:2)']);
                uECI = DCM * uECEF;
                rECI = CONST.R_E * uECI;
                if acos(uECI' * (rObs - rECI) / norm(rObs - rECI)) < (pi/2 - OPTIONS.minEl)
                    timeSinceLastGroundPacket(j, k) = 0;
                end
            end
        end
        % Satellite-to-satellite communication
        if OPTIONS.satToSatCommsEnabled
            for k = 1:size(OBS, 2)
                rObs_1 = OBS(k).xMat(j, 1:3)';
                for i = 1:(size(OBS, 2)-1)
                    index = i;
                    if i >= k
                        index = index + 1;
                    end
                    currTime = timeSinceLastGroundPacket(j, k);
                    advTime = timeSinceLastGroundPacket(j, index);
                    rObs_2 = OBS(index).xMat(j, 1:3)';
                    dr = norm(rObs_2 - rObs_1);
                    if advTime < currTime && dr < OPTIONS.maxDistance && isAboveTheHorizon(rObs_1, rObs_2, 0, initializeAstronomicalConstants().R_E + 100)
                        timeSinceLastGroundPacket(j, k) = advTime;
                    end
                end
            end
        end
    end
end